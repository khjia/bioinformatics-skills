#!/usr/bin/env python3
"""Filter BRAKER4 annotation (AUGUSTUS models + StringTie-2 UTR, braker_utr.gtf).

Rules (same as the fig annotation_v13 pipeline, minus TEsorter):
  1. complete ORF: phase 0, CDS length %3 == 0, ACGT only, ATG start,
     terminal stop, no internal stop, no X, aa length >= --min-aa
  2. repeat-array false-positive single-exon genes: one CDS exon,
     soft-masked CDS fraction >= --max-repeat-single-ev0, no evidence at all
     (no exon support, no intron support, no 5'/3' UTR)

Input is GTF (braker_utr.gtf[.gz]) or GFF3.  In GTF input the AUGUSTUS stop
codon is a separate feature outside CDS and the StringTie-2 UTR can extend
past the exon boundaries, so CDS is rebuilt as CDS + terminal stop codon and
exons as the union of CDS and UTR intervals.

Gene IDs are rewritten to <prefix><chr, --chr-digits>G<5-digit>00[/.N]; full
and longest GFF3, protein/CDS FASTA and ID maps are written.
"""
import argparse
import gzip
import re
from collections import OrderedDict, defaultdict

CODON = {}
_bases = "TCAG"
_aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_idx = 0
for _a in _bases:
    for _b in _bases:
        for _c in _bases:
            CODON[_a + _b + _c] = _aas[_idx]
            _idx += 1

_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(_RC)[::-1]


def open_any(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p, "r")


def parse_gff_attrs(s):
    d = OrderedDict()
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d


def parse_gtf_attrs(s):
    d = {}
    for m in re.finditer(r'(\S+)\s+"([^"]*)"', s):
        d[m.group(1)] = m.group(2)
    return d


def read_fasta(path):
    seqs = OrderedDict()
    name = None
    buf = []
    with open_any(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def read_support(path):
    sup = {}
    cols = None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            if cols is None:
                cols = line.rstrip("\n").split("\t")
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) >= 2:
                sup[c[1]] = dict(zip(cols, c))
    return sup


def merge_intervals(iv):
    if not iv:
        return []
    iv = sorted(iv)
    out = [list(iv[0])]
    for s, e in iv[1:]:
        # intervals are 1-based inclusive: [a,b] and [b+1,c] are contiguous
        if s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(s, e) for s, e in out]


def load_annotation(path):
    """Return gene_rows, tx_rows, tx_parent, tx_children for GTF or GFF3."""
    gene_rows, tx_rows, tx_parent = {}, {}, {}
    tx_children = defaultdict(list)

    if path.endswith((".gtf", ".gtf.gz")):
        raw = defaultdict(lambda: {"cds": [], "stop": [], "utr": [], "codon": []})
        with open_any(path) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9:
                    continue
                ft = f[2]
                a = parse_gtf_attrs(f[8])
                gid = a.get("gene_id", "")
                tid = a.get("transcript_id", "")
                if ft == "gene":
                    g = list(f)
                    g[8] = "ID=%s;Name=%s" % (gid, gid)
                    gene_rows[gid] = g
                elif ft in ("transcript", "mRNA"):
                    tx_parent[tid] = gid
                    t = list(f)
                    t[2] = "mRNA"
                    t[8] = "ID=%s;Parent=%s;Name=%s" % (tid, gid, tid)
                    tx_rows[tid] = t
                elif ft == "CDS" and tid:
                    raw[tid]["cds"].append((int(f[3]), int(f[4])))
                elif ft == "stop_codon" and tid:
                    raw[tid]["codon"].append((int(f[3]), int(f[4]), ft))
                    raw[tid]["stop"].append((int(f[3]), int(f[4])))
                elif ft == "start_codon" and tid:
                    raw[tid]["codon"].append((int(f[3]), int(f[4]), ft))
                elif ft in ("five_prime_UTR", "three_prime_UTR") and tid:
                    raw[tid]["utr"].append((int(f[3]), int(f[4]), ft))
        for tid, d in raw.items():
            if not d["cds"] or tid not in tx_rows:
                continue
            t = tx_rows[tid]
            seqid, strand, source = t[0], t[6], t[1]
            cds_iv = list(d["cds"])
            for s, e in d["stop"]:
                # AUGUSTUS writes the stop codon as its own feature; add it to
                # the CDS unless it already lies inside a CDS interval
                if not any(s <= b and e >= a for a, b in cds_iv):
                    cds_iv.append((s, e))
            cds_merged = merge_intervals(cds_iv)
            # StringTie-2 reports the stop codon itself as a 3'UTR and other
            # UTR blocks can reach into the CDS; clip every UTR to the part
            # outside the coding region
            utr_iv = []
            for s, e, ft in d["utr"]:
                segs = [(s, e)]
                for a, b in cds_merged:
                    nxt = []
                    for x, y in segs:
                        if y < a or x > b:
                            nxt.append((x, y))
                        else:
                            if x < a:
                                nxt.append((x, a - 1))
                            if y > b:
                                nxt.append((b + 1, y))
                    segs = nxt
                for x, y in segs:
                    utr_iv.append((x, y, ft))
            exon_merged = merge_intervals(
                cds_merged + [(s, e) for s, e, _ in utr_iv])
            rev = strand == "-"
            ordered = sorted(cds_merged, reverse=rev)
            phase = {}
            cum = 0
            for a, b in ordered:
                phase[(a, b)] = (3 - cum % 3) % 3
                cum += b - a + 1
            for a, b in cds_merged:
                tx_children[tid].append([
                    seqid, source, "CDS", str(a), str(b), ".", strand,
                    str(phase[(a, b)]), "Parent=%s" % tid])
            for a, b in exon_merged:
                tx_children[tid].append([
                    seqid, source, "exon", str(a), str(b), ".", strand, ".",
                    "Parent=%s" % tid])
            for s, e, ft in utr_iv:
                tx_children[tid].append([
                    seqid, source, ft, str(s), str(e), ".", strand, ".",
                    "Parent=%s" % tid])
            for s, e, ft in d["codon"]:
                tx_children[tid].append([
                    seqid, source, ft, str(s), str(e), ".", strand, "0",
                    "Parent=%s" % tid])
        return gene_rows, tx_rows, tx_parent, tx_children

    with open_any(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            ft = f[2]
            a = parse_gff_attrs(f[8])
            if ft == "gene":
                gene_rows[a["ID"]] = list(f)
            elif ft in ("transcript", "mRNA"):
                tid = a["ID"]
                tx_rows[tid] = list(f)
                tx_parent[tid] = a.get("Parent", "")
            else:
                par = a.get("Parent", "")
                if par:
                    tx_children[par].append(list(f))
    return gene_rows, tx_rows, tx_parent, tx_children


def chrom_code(seq, digits):
    m = re.match(r"chr0*(\d+)[a-z]?$", seq, re.I)
    if m:
        n = int(m.group(1))
        return ("%0*d" % (digits, n)), 0, n
    if seq.lower() in ("mt", "chrm", "chrmt", "mitochondrion"):
        return "Mt", 1, 1
    if seq.lower() in ("pt", "cp", "chrpt", "chrc", "chloroplast", "plastid"):
        return "Pt", 1, 2
    return "Un", 2, 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gff", required=True, help="braker_utr.gtf(.gz) or GFF3")
    ap.add_argument("--genome-masked", required=True)
    ap.add_argument("--support", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--chr-digits", type=int, default=3)
    ap.add_argument("--min-aa", type=int, default=50)
    ap.add_argument("--max-repeat-single-ev0", type=float, default=0.50)
    ap.add_argument("--species", default="")
    ap.add_argument("--gene-tag", default="G", help="letter between chrom code and number (G=HC, L=LC)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--filter-report", required=True)
    args = ap.parse_args()

    genome = read_fasta(args.genome_masked)
    tx_sup = read_support(args.support)
    seq_order = list(genome.keys())
    seq_rank = {s: i for i, s in enumerate(seq_order)}

    gene_rows, tx_rows, tx_parent, tx_children = load_annotation(args.gff)

    kept_tx = {}
    reasons = defaultdict(int)
    skipped_empty_mrna = 0
    total_eval = 0
    tx_seq = {}

    with open(args.filter_report, "w") as rep:
        rep.write(
            "transcript\tgene\tseqid\tstrand\tn_cds_exons\tcds_len\taa_len\t"
            "first_phase\tmasked_frac\thas_ev\tstatus\n"
        )
        for tid, f in tx_rows.items():
            gid = tx_parent.get(tid, "")
            children = tx_children.get(tid, [])
            cds_rows = [c for c in children if c[2] == "CDS"]
            if not cds_rows:
                skipped_empty_mrna += 1
                continue
            total_eval += 1
            seqid = f[0]
            strand = f[6]
            cds_sorted = sorted(cds_rows, key=lambda c: (int(c[3]), int(c[4])))
            first_cds = cds_sorted[0] if strand == "+" else cds_sorted[-1]
            first_phase = first_cds[7]
            seq = genome.get(seqid, "")
            raw_cds = "".join(seq[int(c[3]) - 1:int(c[4])] for c in cds_sorted)
            masked_frac = (
                sum(raw_cds.count(ch) for ch in "acgtn") / len(raw_cds)
                if raw_cds else 0.0
            )
            cds = raw_cds.upper()
            if strand == "-":
                cds = revcomp(cds)

            has_5 = any(c[2] == "five_prime_UTR" for c in children)
            has_3 = any(c[2] == "three_prime_UTR" for c in children)
            sup = tx_sup.get(tid, {})
            ev_ex = float(sup.get("pct_exons_sup_any", 0) or 0) > 0
            in_val = sup.get("pct_introns_sup_any", "NA")
            ev_in = float(in_val) > 0 if in_val not in ("NA", "", "-") else False
            has_ev = ev_ex or ev_in or has_5 or has_3

            status = "pass"
            aa = ""
            if first_phase not in ("0", "."):
                status = "nonzero_phase"
            elif len(cds) % 3 != 0:
                status = "frame"
            elif any(ch not in "ACGT" for ch in cds):
                status = "ambiguous_base"
            elif not cds.startswith("ATG"):
                status = "no_start"
            else:
                aa = "".join(CODON.get(cds[i:i + 3], "X") for i in range(0, len(cds), 3))
                if "*" in aa[:-1]:
                    status = "internal_stop"
                elif not aa.endswith("*"):
                    status = "no_stop"
                elif "X" in aa:
                    status = "ambiguous_aa"
                elif len(aa) - 1 < args.min_aa:
                    status = "too_short"
                elif len(cds_sorted) == 1 and masked_frac >= args.max_repeat_single_ev0 and not has_ev:
                    status = "repeat_single_exon_zero_ev"

            aa_len = max(len(aa) - 1, 0) if aa else 0
            rep.write(
                "%s\t%s\t%s\t%s\t%d\t%d\t%d\t%s\t%.4f\t%d\t%s\n"
                % (tid, gid, seqid, strand, len(cds_sorted), len(cds), aa_len,
                   first_phase, masked_frac, int(has_ev), status)
            )
            if status == "pass":
                kept_tx[tid] = {
                    "cds_len": len(cds),
                    "aa_len": aa_len,
                    "has_5utr": has_5,
                    "has_3utr": has_3,
                    "masked_frac": masked_frac,
                    "has_ev": has_ev,
                }
                tx_seq[tid] = (cds, aa[:-1])
            else:
                reasons[status] += 1

    gene_to_txs = defaultdict(list)
    for tid in kept_tx:
        gene_to_txs[tx_parent[tid]].append(tid)

    gene_bounds = {}
    for gid, tids in gene_to_txs.items():
        g = gene_rows[gid]
        starts = [int(tx_rows[t][3]) for t in tids]
        ends = [int(tx_rows[t][4]) for t in tids]
        gene_bounds[gid] = (g[0], min(starts), max(ends), g[6])

    ranked_genes = sorted(
        gene_bounds.items(),
        key=lambda kv: (
            chrom_code(kv[1][0], args.chr_digits)[1],
            chrom_code(kv[1][0], args.chr_digits)[2],
            seq_rank.get(kv[1][0], 999999),
            kv[1][1], kv[1][2], kv[0],
        ),
    )

    counters = defaultdict(int)
    gid_map = OrderedDict()
    for old_g, (seqid, s, e, strand) in ranked_genes:
        code = chrom_code(seqid, args.chr_digits)[0]
        counters[code] += 1
        gid_map[old_g] = "%s%s%s%05d00" % (args.prefix, code, args.gene_tag, counters[code])

    tx_map = OrderedDict()
    longest_tx = set()
    gene_ordered_txs = {}
    for old_g, new_g in gid_map.items():
        tids = sorted(gene_to_txs[old_g],
                      key=lambda t: (int(tx_rows[t][3]), int(tx_rows[t][4]), t))
        gene_ordered_txs[old_g] = tids
        for idx, tid in enumerate(tids, 1):
            tx_map[tid] = "%s.%d" % (new_g, idx)
        best = max(tids, key=lambda t: (kept_tx[t]["cds_len"],
                                        int(tx_rows[t][4]) - int(tx_rows[t][3]),
                                        -tids.index(t)))
        longest_tx.add(best)

    feat_order = {
        "exon": 1, "five_prime_UTR": 2, "start_codon": 3, "CDS": 4,
        "stop_codon": 5, "three_prime_UTR": 6,
    }

    def write_gff(path, only_longest=False):
        with open(path, "w") as out:
            out.write("##gff-version 3\n")
            if args.species:
                out.write("##species=%s\n" % args.species)
            for old_g, new_g in gid_map.items():
                g = list(gene_rows[old_g])
                tids = [t for t in gene_ordered_txs[old_g]
                        if (not only_longest or t in longest_tx)]
                g[3] = str(min(int(tx_rows[t][3]) for t in tids))
                g[4] = str(max(int(tx_rows[t][4]) for t in tids))
                g[8] = "ID=%s;Name=%s" % (new_g, new_g)
                out.write("\t".join(g) + "\n")
                for tid in tids:
                    new_t = tx_map[tid]
                    t = list(tx_rows[tid])
                    t[2] = "mRNA"
                    t[8] = "ID=%s;Parent=%s;Name=%s" % (new_t, new_g, new_t)
                    out.write("\t".join(t) + "\n")
                    kids = [c for c in tx_children[tid] if c[2] in feat_order]
                    kids.sort(key=lambda c: (feat_order[c[2]], int(c[3]), int(c[4])))
                    sub_cnt = defaultdict(int)
                    for c in kids:
                        c2 = list(c)
                        ft = c2[2]
                        sub_cnt[ft] += 1
                        c2[8] = "ID=%s:%s:%d;Parent=%s" % (new_t, ft, sub_cnt[ft], new_t)
                        out.write("\t".join(c2) + "\n")

    write_gff("%s/%s.genes.gff3" % (args.out_dir, args.prefix), only_longest=False)
    write_gff("%s/%s.longest.gff3" % (args.out_dir, args.prefix), only_longest=True)

    def write_fa(path, tids, idx):
        with open(path, "w") as fh:
            for tid in tids:
                fh.write(">%s\n%s\n" % (tx_map[tid], tx_seq[tid][idx]))

    all_tids = list(tx_map)
    longest_tids = [t for t in all_tids if t in longest_tx]
    write_fa("%s/%s.protein.fa" % (args.out_dir, args.prefix), all_tids, 1)
    write_fa("%s/%s.protein.longest.fa" % (args.out_dir, args.prefix), longest_tids, 1)
    write_fa("%s/%s.cds.fa" % (args.out_dir, args.prefix), all_tids, 0)
    write_fa("%s/%s.cds.longest.fa" % (args.out_dir, args.prefix), longest_tids, 0)

    with open("%s/%s.id_map.gene.tsv" % (args.out_dir, args.prefix), "w") as gm:
        gm.write("old_gene\tnew_gene\tseqid\tstart\tend\tstrand\tn_transcripts\n")
        for old_g, new_g in gid_map.items():
            seqid, s, e, strand = gene_bounds[old_g]
            gm.write("%s\t%s\t%s\t%d\t%d\t%s\t%d\n"
                     % (old_g, new_g, seqid, s, e, strand,
                        len(gene_ordered_txs[old_g])))

    with open("%s/%s.id_map.transcript.tsv" % (args.out_dir, args.prefix), "w") as tm:
        tm.write("old_transcript\tnew_transcript\told_gene\tnew_gene\tcds_len\taa_len\t"
                 "has_5utr\thas_3utr\tmasked_frac\thas_ev\tis_longest\n")
        for old_g, new_g in gid_map.items():
            for tid in gene_ordered_txs[old_g]:
                i = kept_tx[tid]
                tm.write("%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%.4f\t%d\t%d\n"
                         % (tid, tx_map[tid], old_g, new_g, i["cds_len"], i["aa_len"],
                            int(i["has_5utr"]), int(i["has_3utr"]), i["masked_frac"],
                            int(i["has_ev"]), int(tid in longest_tx)))

    n5 = sum(1 for v in kept_tx.values() if v["has_5utr"])
    n3 = sum(1 for v in kept_tx.values() if v["has_3utr"])
    nany = sum(1 for v in kept_tx.values() if v["has_5utr"] or v["has_3utr"])
    nmulti = sum(1 for v in gene_ordered_txs.values() if len(v) > 1)

    print("INPUT_GENES=%d" % len(gene_rows))
    print("INPUT_TRANSCRIPTS=%d (skipped_no_CDS=%d)" % (total_eval, skipped_empty_mrna))
    print("KEPT_GENES=%d (multi_isoform_genes=%d)" % (len(gid_map), nmulti))
    print("KEPT_TRANSCRIPTS=%d" % len(kept_tx))
    if kept_tx:
        print("UTR_TRANSCRIPTS: 5UTR=%d (%.1f%%) 3UTR=%d (%.1f%%) anyUTR=%d (%.1f%%)"
              % (n5, 100 * n5 / len(kept_tx), n3, 100 * n3 / len(kept_tx),
                 nany, 100 * nany / len(kept_tx)))
    print("REMOVED_TRANSCRIPTS_BY_REASON:")
    for k, v in sorted(reasons.items(), key=lambda x: -x[1]):
        print("  %s=%d" % (k, v))
    print("GENES_PER_CHROM:")
    for code in sorted(counters.keys(), key=lambda x: (0 if x.isdigit() else (1 if x == "Mt" else (2 if x == "Pt" else 3)), x)):
        print("  %s%s: %d" % (args.prefix, code, counters[code]))


if __name__ == "__main__":
    main()
