#!/usr/bin/env python3
"""Filter BRAKER4 GFF3 (with native UTRs) for:
  1. Valid complete ORFs (>= --min-aa aa, phase 0, len%3==0, ACGT only, ATG start, terminal stop, no internal stop/X)
  2. Repeat-array false-positive single-exon ab-initio genes:
     single-CDS-exon AND soft-masked CDS fraction >= --max-repeat-single-ev0 AND zero extrinsic evidence
     (pct_exons_sup_any == 0, no intron support, no 5'/3'-UTR).
Rename genes/transcripts to <prefix><chr>G<5-digit>00(.N) and emit full & longest GFF3s + ID maps.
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


def revcomp(s: str) -> str:
    return s.translate(_RC)[::-1]


def open_any(p: str):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p, "r")


def parse_attrs(s: str) -> OrderedDict:
    d = OrderedDict()
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d


def read_fasta(path: str):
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


def read_support(path: str):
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


def chrom_code(seq: str):
    m = re.match(r"chr0*(\d+)[a-z]?$", seq, re.I)
    if m:
        return f"{int(m.group(1)):02d}", 0, int(m.group(1))
    return "Un", 1, 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gff", required=True)
    ap.add_argument("--genome-masked", required=True)
    ap.add_argument("--support", required=True)
    ap.add_argument("--prefix", default="Fc003a")
    ap.add_argument("--min-aa", type=int, default=50)
    ap.add_argument("--max-repeat-single-ev0", type=float, default=0.50)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--filter-report", required=True)
    args = ap.parse_args()

    genome = read_fasta(args.genome_masked)
    tx_sup = read_support(args.support)
    seq_order = list(genome.keys())
    seq_rank = {s: i for i, s in enumerate(seq_order)}

    gene_rows = {}
    tx_rows = {}
    tx_parent = {}
    tx_children = defaultdict(list)

    for line in open_any(args.gff):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        ft = f[2]
        a = parse_attrs(f[8])
        if ft == "gene":
            gene_rows[a["ID"]] = f
        elif ft in ("transcript", "mRNA"):
            tid = a["ID"]
            tx_rows[tid] = f
            tx_parent[tid] = a.get("Parent", "")
        else:
            par = a.get("Parent", "")
            if par:
                tx_children[par].append(f)

    kept_tx = {}
    reasons = defaultdict(int)
    skipped_empty_mrna = 0
    total_eval = 0

    with open(args.filter_report, "w") as rep:
        rep.write(
            "transcript\tgene\tseqid\tstrand\tn_cds_exons\tcds_len\taa_len\t"
            "first_phase\tmasked_frac\thas_ev\tstatus\n"
        )
        for tid, f in tx_rows.items():
            gid = tx_parent[tid]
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
                if raw_cds
                else 0.0
            )
            cds = raw_cds.upper()
            if strand == "-":
                cds = revcomp(cds)

            has_5 = any(c[2] == "five_prime_UTR" for c in children)
            has_3 = any(c[2] == "three_prime_UTR" for c in children)
            sup = tx_sup.get(tid, {})
            ev_ex = float(sup.get("pct_exons_sup_any", 0)) > 0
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
                f"{tid}\t{gid}\t{seqid}\t{strand}\t{len(cds_sorted)}\t{len(cds)}\t{aa_len}\t"
                f"{first_phase}\t{masked_frac:.4f}\t{int(has_ev)}\t{status}\n"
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
            chrom_code(kv[1][0])[1],
            chrom_code(kv[1][0])[2],
            seq_rank.get(kv[1][0], 999999),
            kv[1][1],
            kv[1][2],
            kv[0],
        ),
    )

    counters = defaultdict(int)
    gid_map = OrderedDict()
    for old_g, (seqid, s, e, strand) in ranked_genes:
        code = chrom_code(seqid)[0]
        counters[code] += 1
        gid_map[old_g] = f"{args.prefix}{code}G{counters[code]:05d}00"

    tx_map = OrderedDict()
    longest_tx = set()
    gene_ordered_txs = {}
    for old_g, new_g in gid_map.items():
        tids = sorted(
            gene_to_txs[old_g],
            key=lambda t: (int(tx_rows[t][3]), int(tx_rows[t][4]), t),
        )
        gene_ordered_txs[old_g] = tids
        for idx, tid in enumerate(tids, 1):
            tx_map[tid] = f"{new_g}.{idx}"
        best = max(
            tids,
            key=lambda t: (
                kept_tx[t]["cds_len"],
                int(tx_rows[t][4]) - int(tx_rows[t][3]),
                -tids.index(t),
            ),
        )
        longest_tx.add(best)

    feat_order = {
        "exon": 1,
        "five_prime_UTR": 2,
        "start_codon": 3,
        "CDS": 4,
        "stop_codon": 5,
        "three_prime_UTR": 6,
    }

    def write_gff(path, only_longest=False):
        with open(path, "w") as out:
            out.write("##gff-version 3\n")
            for old_g, new_g in gid_map.items():
                g = list(gene_rows[old_g])
                tids = [t for t in gene_ordered_txs[old_g] if (not only_longest or t in longest_tx)]
                g_start = min(int(tx_rows[t][3]) for t in tids)
                g_end = max(int(tx_rows[t][4]) for t in tids)
                g[3] = str(g_start)
                g[4] = str(g_end)
                g[8] = f"ID={new_g};Name={new_g}"
                out.write("\t".join(g) + "\n")
                for tid in tids:
                    new_t = tx_map[tid]
                    t = list(tx_rows[tid])
                    t[2] = "mRNA"
                    t[8] = f"ID={new_t};Parent={new_g};Name={new_t}"
                    out.write("\t".join(t) + "\n")
                    kids = [c for c in tx_children[tid] if c[2] in feat_order]
                    kids.sort(key=lambda c: (feat_order[c[2]], int(c[3]), int(c[4])))
                    sub_cnt = defaultdict(int)
                    for c in kids:
                        c2 = list(c)
                        ft = c2[2]
                        sub_cnt[ft] += 1
                        c2[8] = f"ID={new_t}:{ft}:{sub_cnt[ft]};Parent={new_t}"
                        out.write("\t".join(c2) + "\n")

    write_gff(f"{args.out_dir}/{args.prefix}.genes.gff3", only_longest=False)
    write_gff(f"{args.out_dir}/{args.prefix}.longest.gff3", only_longest=True)

    with open(f"{args.out_dir}/{args.prefix}.id_map.gene.tsv", "w") as gm:
        gm.write("old_gene\tnew_gene\tseqid\tstart\tend\tstrand\tn_transcripts\n")
        for old_g, new_g in gid_map.items():
            seqid, s, e, strand = gene_bounds[old_g]
            gm.write(f"{old_g}\t{new_g}\t{seqid}\t{s}\t{e}\t{strand}\t{len(gene_ordered_txs[old_g])}\n")

    with open(f"{args.out_dir}/{args.prefix}.id_map.transcript.tsv", "w") as tm:
        tm.write(
            "old_transcript\tnew_transcript\told_gene\tnew_gene\tcds_len\taa_len\t"
            "has_5utr\thas_3utr\tmasked_frac\thas_ev\tis_longest\n"
        )
        for old_g, new_g in gid_map.items():
            for tid in gene_ordered_txs[old_g]:
                info = kept_tx[tid]
                tm.write(
                    f"{tid}\t{tx_map[tid]}\t{old_g}\t{new_g}\t{info['cds_len']}\t{info['aa_len']}\t"
                    f"{int(info['has_5utr'])}\t{int(info['has_3utr'])}\t{info['masked_frac']:.4f}\t"
                    f"{int(info['has_ev'])}\t{int(tid in longest_tx)}\n"
                )

    n_5utr = sum(1 for v in kept_tx.values() if v["has_5utr"])
    n_3utr = sum(1 for v in kept_tx.values() if v["has_3utr"])
    n_any_utr = sum(1 for v in kept_tx.values() if v["has_5utr"] or v["has_3utr"])
    n_genes_multi = sum(1 for v in gene_ordered_txs.values() if len(v) > 1)

    print(f"INPUT_GENES={len(gene_rows)}")
    print(f"INPUT_TRANSCRIPTS={total_eval} (skipped_empty_agat_mrna={skipped_empty_mrna})")
    print(f"KEPT_GENES={len(gid_map)} (multi_isoform_genes={n_genes_multi})")
    print(f"KEPT_TRANSCRIPTS={len(kept_tx)}")
    print(
        f"UTR_TRANSCRIPTS: 5UTR={n_5utr} ({100*n_5utr/len(kept_tx):.1f}%) "
        f"3UTR={n_3utr} ({100*n_3utr/len(kept_tx):.1f}%) "
        f"anyUTR={n_any_utr} ({100*n_any_utr/len(kept_tx):.1f}%)"
    )
    print("REMOVED_TRANSCRIPTS_BY_REASON:")
    for k, v in sorted(reasons.items(), key=lambda x: -x[1]):
        print(f"  {k}={v}")
    print("GENES_PER_CHROM_CODE:")
    for code in sorted(counters.keys(), key=lambda x: (x == "Un", x)):
        print(
            f"  {args.prefix}{code}: {counters[code]} "
            f"(first={args.prefix}{code}G0000100, last={args.prefix}{code}G{counters[code]:05d}00)"
        )


if __name__ == "__main__":
    main()
