#!/usr/bin/env python3
"""Evidence-based tiering of BRAKER4 transcripts (Pv25_08, EDTA-masked run).

Outputs (in --out-dir):
  evidence_table.tsv       one row per transcript with all evidence + decision
  keep_HC.tx.lst           transcripts going to the high-confidence set
  keep_LC.tx.lst           transcripts going to the low-confidence archive
  removed_TE.tx.lst        TE-derived transcripts (archived separately)
  fusion_candidates.tsv    possible fused gene models (vs P. vulgaris RefSeq)
  split_candidates.tsv     possible split gene models (vs P. vulgaris RefSeq)
  classify_report.txt      counts
"""
import argparse, re, gzip, os
from collections import defaultdict, OrderedDict

TE_TITLE = re.compile(
    r"retrotrans|transpos|reverse transcriptase|integrase|gag-pol|gag/pol|polyprotein|"
    r"\bpol protein|\bgag\b|copia|gypsy|\bTy[13]\b|retrovir|RNA-directed DNA polymerase|"
    r"mutator|helitron|athila|LINE-1|non-LTR|\bMULE\b|\bTNP\b", re.I)
UNINFORMATIVE = re.compile(r"uncharacteri[sz]ed|hypothetical|unnamed protein|predicted protein|"
                           r"unknown protein|putative protein\b", re.I)
TE_PFAM = re.compile(
    r"^(RVT_\d|rve$|RVP|Retrotran|Retrotrans_gag|gag[-_]|RT_RNaseH|zf-RVT|Transpos|DDE_Tnp|MULE$|"
    r"DBD_Tnp|Dimer_Tnp|Plant_tran|Helitron|ATHILA|Tnp_|Integrase_H2C2|DUF4218|DUF4216|Ty3_capsid|"
    r"Retrotran_gag|UBN2)", re.I)


def open_any(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def attrs(s):
    d = {}
    for kv in s.strip().split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d


def read_fasta(p):
    seqs, name, buf = OrderedDict(), None, []
    with open_any(p) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def merge(iv):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def cov_len(iv):
    return sum(e - s + 1 for s, e in merge(iv))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gff", required=True)
    ap.add_argument("--genome-masked", required=True)
    ap.add_argument("--support", required=True)
    ap.add_argument("--diamond", nargs="+", required=True)
    ap.add_argument("--pfam-domtbl", required=True)
    ap.add_argument("--tesorter", default="")
    ap.add_argument("--gene-counts", required=True)
    ap.add_argument("--busco-table", required=True)
    ap.add_argument("--exclude-seqs", default="", help="comma list of seqids (organelle) to set aside")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--hom-cov", type=float, default=0.5)
    ap.add_argument("--short-cds", type=int, default=300)
    ap.add_argument("--tpm-min", type=float, default=1.0)
    ap.add_argument("--tpm-hc", type=float, default=2.0)
    ap.add_argument("--repeat-frac", type=float, default=0.5)
    ap.add_argument("--ref-species-tag", default="[Phaseolus vulgaris]",
                    help="Species tag in DIAMOND stitle used for fusion/split detection")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    excl = set(x for x in a.exclude_seqs.split(",") if x)

    # ---------- annotation ----------
    tx = OrderedDict()   # tid -> dict
    with open_any(a.gff) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            ft, at = f[2], attrs(f[8])
            if ft in ("transcript", "mRNA"):
                tid = at["ID"]
                if tid not in tx:
                    tx[tid] = dict(gene=at.get("Parent", at.get("gene_id")), seq=f[0], strand=f[6],
                                   start=int(f[3]), end=int(f[4]), cds=[], introns=[], utr5=False, utr3=False)
            elif ft in ("CDS", "intron", "five_prime_UTR", "three_prime_UTR"):
                tid = at.get("Parent")
                if tid not in tx:
                    continue
                if ft == "CDS":
                    tx[tid]["cds"].append((int(f[3]), int(f[4])))
                elif ft == "intron":
                    tx[tid]["introns"].append((int(f[3]), int(f[4])))
                elif ft == "five_prime_UTR":
                    tx[tid]["utr5"] = True
                else:
                    tx[tid]["utr3"] = True
    tx = OrderedDict((k, v) for k, v in tx.items() if v["cds"])

    genome = read_fasta(a.genome_masked)
    for tid, t in tx.items():
        s = genome[t["seq"]]
        cm = merge(t["cds"])
        t["cds"] = [tuple(x) for x in cm]
        raw = "".join(s[x - 1:y] for x, y in cm)
        t["cds_len"] = len(raw)
        t["masked"] = sum(raw.count(c) for c in "acgtn") / len(raw) if raw else 0
        t["n_cds"] = len(cm)
        t["intron_chain"] = tuple(sorted(set(t["introns"])))

    # ---------- support ----------
    sup, cols = {}, None
    with open(a.support) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if cols is None:
                cols = c
                continue
            sup[c[1]] = dict(zip(cols, c))

    def fnum(v):
        try:
            return float(v)
        except Exception:
            return None

    # ---------- diamond ----------
    hom = defaultdict(lambda: dict(good=None, conserved=None, any_nonte=None, best=None, best_te=False))
    pv_hits = defaultdict(list)
    for p in a.diamond:
        with open(p) as fh:
            for line in fh:
                c = line.rstrip("\n").split("\t")
                q, sid = c[0], c[1]
                pid, qlen, slen = float(c[2]), int(c[4]), int(c[5])
                qs, qe, ss, se = int(c[6]), int(c[7]), int(c[8]), int(c[9])
                ev, bs, title = float(c[10]), float(c[11]), c[12] if len(c) > 12 else ""
                qcov, scov = (qe - qs + 1) / qlen, (se - ss + 1) / slen
                h = hom[q]
                is_te = bool(TE_TITLE.search(title))
                rec = (bs, sid, title, qcov, scov, pid)
                if h["best"] is None or bs > h["best"][0]:
                    h["best"], h["best_te"] = rec, is_te
                if not is_te:
                    if h["any_nonte"] is None or bs > h["any_nonte"][0]:
                        h["any_nonte"] = rec
                    if ev <= 1e-10 and qcov >= a.hom_cov and scov >= a.hom_cov:
                        if h["conserved"] is None or bs > h["conserved"][0]:
                            h["conserved"] = rec
                        if not UNINFORMATIVE.search(title):
                            if h["good"] is None or bs > h["good"][0]:
                                h["good"] = rec
                if a.ref_species_tag and a.ref_species_tag in title and not is_te:
                    pv_hits[q].append((sid, qs, qe, ss, se, slen, bs))

    # ---------- pfam ----------
    pf = defaultdict(set)
    with open(a.pfam_domtbl) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.split()
            if len(c) > 4:
                pf[c[0]].add(c[3])

    # ---------- TEsorter ----------
    tes = {}
    if a.tesorter and os.path.exists(a.tesorter):
        with open(a.tesorter) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                c = line.rstrip("\n").split("\t")
                tid = c[0].split("#")[0]
                tes[tid] = "/".join(c[1:3]) if len(c) > 2 else c[1] if len(c) > 1 else "TE"

    # ---------- expression ----------
    tpm_max, tpm_nlib = {}, {}
    rows, lens = [], {}
    with open(a.gene_counts) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            c = line.rstrip("\n").split("\t")
            lens[c[0]] = int(c[5])
            rows.append((c[0], [float(x) for x in c[6:]]))
    nlib = len(rows[0][1])
    tot = [0.0] * nlib
    for g, v in rows:
        L = lens[g] / 1000.0
        for i in range(nlib):
            tot[i] += v[i] / L
    for g, v in rows:
        L = lens[g] / 1000.0
        tp = [(v[i] / L) / tot[i] * 1e6 if tot[i] else 0 for i in range(nlib)]
        tpm_max[g] = max(tp)
        tpm_nlib[g] = sum(1 for x in tp if x >= 1)

    # ---------- BUSCO ----------
    busco = {}
    with open(a.busco_table) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) > 2 and c[1] in ("Complete", "Duplicated", "Fragmented"):
                busco[re.sub(r"^anno\d+\.", "", c[2])] = c[1]

    # Guard against unannotated rDNA / satellite / tandem-repeat arrays in RefSeq
    # labeled "uncharacterized/hypothetical protein" (e.g. >10 distinct genes hitting
    # the exact same uninformative subject ID).
    unchar_sub_genes = defaultdict(set)
    for tid, t in tx.items():
        h = hom[tid]
        if h["conserved"] is not None and h["good"] is None:
            unchar_sub_genes[h["conserved"][1]].add(t["gene"])
    high_copy_unchar = {sid for sid, gs in unchar_sub_genes.items() if len(gs) > 10}

    # ---------- classify ----------
    reason = defaultdict(int)
    for tid, t in tx.items():
        s = sup.get(tid, {})
        exs = fnum(s.get("pct_exons_sup_any")) or 0
        ins_any = fnum(s.get("pct_introns_sup_any"))
        ins_rna = fnum(s.get("pct_introns_sup_rnaseq"))
        n_int_any = int(s.get("introns_sup_any", 0) or 0)
        has_utr = t["utr5"] or t["utr3"]
        has_ev = exs > 0 or n_int_any > 0 or has_utr
        h = hom[tid]
        good = h["good"] is not None
        conserved = (h["conserved"] is not None) and (good or h["conserved"][1] not in high_copy_unchar)
        anyh = h["any_nonte"] is not None and (h["any_nonte"][1] not in high_copy_unchar)
        domains = pf.get(tid, set())
        te_dom = sorted(d for d in domains if TE_PFAM.search(d))
        nonte_dom = sorted(d for d in domains if not TE_PFAM.search(d))
        te_cls = tes.get(tid, "")
        te_flag = bool(te_dom) or bool(te_cls) or (h["best"] is not None and h["best_te"])
        g = t["gene"]
        tmax = tpm_max.get(g, 0.0)
        bus = busco.get(tid, "")
        single = t["n_cds"] == 1
        protect_te = bool(bus) or good
        protect_rep = bool(bus) or conserved or bool(nonte_dom)

        if t["seq"] in excl:
            dec, why = "ORGANELLE", "organelle_seq"
        elif te_flag and not protect_te:
            dec, why = "TE", "te_derived"
        elif single and not has_ev and t["masked"] >= a.repeat_frac and not protect_rep:
            dec, why = "REMOVE", "repeat_single_exon_no_ev"
        elif (not single) and n_int_any == 0 and exs == 0 and t["masked"] >= a.repeat_frac and not protect_rep:
            dec, why = "REMOVE", "repeat_multi_exon_no_ev"
        elif single and t["cds_len"] < a.short_cds and not anyh and not nonte_dom and tmax < a.tpm_min and not bus:
            dec, why = "REMOVE", "short_single_exon_no_support"
        else:
            if bus:
                dec, why = "HC", "busco"
            elif good:
                dec, why = "HC", "homology_named"
            elif conserved:
                dec, why = "HC", "homology_conserved"
            elif (not single) and n_int_any > 0:
                dec, why = "HC", "intron_support"
            elif nonte_dom:
                dec, why = "HC", "pfam_domain"
            elif single and tmax >= a.tpm_hc and (exs > 0 or has_utr):
                dec, why = "HC", "single_exon_expressed"
            else:
                dec, why = "LC", "weak_evidence"
        t.update(dec=dec, why=why, exs=exs, ins_any=ins_any, ins_rna=ins_rna, has_utr=has_utr,
                 has_ev=has_ev, good=h["good"], anyh=h["any_nonte"], best=h["best"],
                 best_te=h["best_te"], te_dom=te_dom, nonte_dom=nonte_dom, te_cls=te_cls,
                 tmax=tmax, tnlib=tpm_nlib.get(g, 0), busco=bus)
        reason["%s:%s" % (dec, why)] += 1

    # ---------- gene-level: representative + isoform filter ----------
    rank = {"HC": 0, "LC": 1, "TE": 2, "REMOVE": 3, "ORGANELLE": 4}
    genes = defaultdict(list)
    for tid, t in tx.items():
        genes[t["gene"]].append(tid)
    final = {}   # tid -> set label
    gene_tier = {}
    iso_dropped = 0
    for g, tids in genes.items():
        tids.sort(key=lambda x: (rank[tx[x]["dec"]], -tx[x]["cds_len"], x))
        rep = tids[0]
        tier = tx[rep]["dec"]
        gene_tier[g] = tier
        final[rep] = tier
        if tier not in ("HC", "LC"):
            for x in tids[1:]:
                final[x] = tx[x]["dec"]
            continue
        chains = {tx[rep]["intron_chain"]}
        cdss = {tuple(tx[rep]["cds"])}
        for x in tids[1:]:
            tt = tx[x]
            ok = (tt["dec"] in ("HC", "LC") and rank[tt["dec"]] <= rank[tier] and tt["n_cds"] > 1
                  and tt["ins_rna"] is not None and tt["ins_rna"] >= 100
                  and tt["intron_chain"] not in chains and tuple(tt["cds"]) not in cdss)
            if ok:
                final[x] = tier
                chains.add(tt["intron_chain"])
                cdss.add(tuple(tt["cds"]))
            else:
                final[x] = "ISO_DROP"
                iso_dropped += 1

    # ---------- write ----------
    def fmt_hit(r):
        return "NA\tNA\tNA\tNA" if r is None else "%s\t%.2f\t%.2f\t%s" % (r[1], r[3], r[4], r[2].replace("\t", " "))

    with open(os.path.join(a.out_dir, "evidence_table.tsv"), "w") as o:
        o.write("transcript\tgene\tseqid\tstart\tend\tstrand\tn_cds_exons\tcds_len\tmasked_frac\t"
                "pct_exons_sup_any\tpct_introns_sup_any\tpct_introns_sup_rnaseq\thas_utr\t"
                "max_tpm\tn_lib_tpm_ge1\tbusco\t"
                "good_hit\tgood_qcov\tgood_scov\tgood_title\tbest_hit\tbest_qcov\tbest_scov\tbest_title\tbest_is_te\t"
                "te_pfam\tnonte_pfam\ttesorter\tdecision\treason\tfinal_set\n")
        for tid, t in tx.items():
            o.write("\t".join(map(str, [
                tid, t["gene"], t["seq"], t["start"], t["end"], t["strand"], t["n_cds"], t["cds_len"],
                "%.3f" % t["masked"], t["exs"], t["ins_any"], t["ins_rna"], int(t["has_utr"]),
                "%.2f" % t["tmax"], t["tnlib"], t["busco"] or "-",
                fmt_hit(t["good"]), fmt_hit(t["best"]), int(t["best_te"]),
                ",".join(t["te_dom"]) or "-", ",".join(t["nonte_dom"]) or "-", t["te_cls"] or "-",
                t["dec"], t["why"], final[tid]])) + "\n")
    for lab, fn in (("HC", "keep_HC.tx.lst"), ("LC", "keep_LC.tx.lst"), ("TE", "removed_TE.tx.lst")):
        with open(os.path.join(a.out_dir, fn), "w") as o:
            for tid in tx:
                if final[tid] == lab:
                    o.write(tid + "\n")

    # ---------- fusion / split vs P. vulgaris ----------
    reps = {g: tids[0] for g, tids in genes.items() if gene_tier[g] in ("HC", "LC")}
    with open(os.path.join(a.out_dir, "fusion_candidates.tsv"), "w") as o:
        o.write("gene\ttranscript\tqlen_aa\tpv_hit1\tq1\tpv_hit2\tq2\n")
        for g, tid in reps.items():
            hs = [h for h in pv_hits.get(tid, []) if (h[4] - h[3] + 1) / h[5] >= 0.6]
            hs.sort(key=lambda h: -h[6])
            found = None
            for i in range(len(hs)):
                for j in range(i + 1, len(hs)):
                    a1, a2 = hs[i], hs[j]
                    if a1[0] == a2[0]:
                        continue
                    ov = max(0, min(a1[2], a2[2]) - max(a1[1], a2[1]) + 1)
                    short = min(a1[2] - a1[1] + 1, a2[2] - a2[1] + 1)
                    if ov < 0.2 * short:
                        found = (a1, a2)
                        break
                if found:
                    break
            if found:
                a1, a2 = found
                o.write("%s\t%s\t%d\t%s\t%d-%d\t%s\t%d-%d\n" % (g, tid, tx[tid]["cds_len"] // 3 - 1,
                        a1[0], a1[1], a1[2], a2[0], a2[1], a2[2]))
    order = sorted(reps.items(), key=lambda kv: (tx[kv[1]]["seq"], tx[kv[1]]["start"]))
    with open(os.path.join(a.out_dir, "split_candidates.tsv"), "w") as o:
        o.write("gene1\tgene2\tpv_protein\tslen\tsubj1\tsubj2\tdistance\n")
        for (g1, t1), (g2, t2) in zip(order, order[1:]):
            A, B = tx[t1], tx[t2]
            if A["seq"] != B["seq"] or A["strand"] != B["strand"] or B["start"] - A["end"] > 50000:
                continue
            b1 = {h[0]: h for h in pv_hits.get(t1, [])}
            b2 = {h[0]: h for h in pv_hits.get(t2, [])}
            for sid in set(b1) & set(b2):
                h1, h2 = b1[sid], b2[sid]
                c1, c2 = (h1[4] - h1[3] + 1) / h1[5], (h2[4] - h2[3] + 1) / h2[5]
                ov = max(0, min(h1[4], h2[4]) - max(h1[3], h2[3]) + 1)
                if c1 < 0.7 and c2 < 0.7 and ov < 0.2 * min(h1[4] - h1[3] + 1, h2[4] - h2[3] + 1) \
                        and cov_len([(h1[3], h1[4]), (h2[3], h2[4])]) / h1[5] >= 0.8:
                    o.write("%s\t%s\t%s\t%d\t%d-%d\t%d-%d\t%d\n" % (g1, g2, sid, h1[5], h1[3], h1[4],
                            h2[3], h2[4], B["start"] - A["end"]))
                    break

    # ---------- report ----------
    with open(os.path.join(a.out_dir, "classify_report.txt"), "w") as o:
        o.write("input_transcripts\t%d\ninput_genes\t%d\n" % (len(tx), len(genes)))
        for k in sorted(reason):
            o.write("tx_%s\t%d\n" % (k, reason[k]))
        gt = defaultdict(int)
        for g, v in gene_tier.items():
            gt[v] += 1
        for k in sorted(gt):
            o.write("genes_%s\t%d\n" % (k, gt[k]))
        fs = defaultdict(int)
        for v in final.values():
            fs[v] += 1
        for k in sorted(fs):
            o.write("final_tx_%s\t%d\n" % (k, fs[k]))
        for lab in ("HC", "LC"):
            gs = [g for g, v in gene_tier.items() if v == lab]
            if gs:
                se = sum(1 for g in gs if tx[genes[g][0]]["n_cds"] == 1)
                cl = sorted(tx[genes[g][0]]["cds_len"] for g in gs)
                o.write("%s_single_exon_pct\t%.1f\n%s_median_cds\t%d\n" % (lab, 100 * se / len(gs), lab,
                        cl[len(cl) // 2]))
    print(open(os.path.join(a.out_dir, "classify_report.txt")).read())


if __name__ == "__main__":
    main()
