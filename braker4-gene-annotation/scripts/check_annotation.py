#!/usr/bin/env python3
"""Structural and naming validation of the final annotated GFF3 produced by
filter_and_rename_braker.py.

Checks
  * every gene ID matches <prefix><code>G<5 digits>00 and the <code> agrees with
    its seqid (chr01..chr13 -> 01..13, anything else -> Un)
  * gene numbering is contiguous 1..N per code, no duplicates
  * transcript IDs are <gene>.<n> with n contiguous 1..k per gene
  * every mRNA has an existing gene parent; every child has an existing mRNA parent;
    every mRNA has at least one CDS
  * gene start/end equal the span of its transcripts
  * <prefix>.longest.gff3 keeps exactly one transcript per gene and it exists in the full GFF3
  * ID map tables agree with the GFF3 (same gene and transcript sets, no duplicates)
  * optional filter report: the number of `pass` transcripts equals the GFF3 transcript count

Exit 0 = all checks passed.

Usage
  python3 check_annotation.py --gff Fc003b.genes.gff3 --prefix Fc003b \
      --longest Fc003b.longest.gff3 \
      --id-map-gene Fc003b.id_map.gene.tsv \
      --id-map-transcript Fc003b.id_map.transcript.tsv \
      --filter-report orf_filter_report.tsv
"""
import argparse
import re
import sys
from collections import Counter, defaultdict

CHILD_TYPES = {"exon", "CDS", "five_prime_UTR", "three_prime_UTR", "start_codon", "stop_codon"}


def chrom_code(seq):
    m = re.match(r"chr0*(\d+)[a-z]?$", seq, re.I)
    if m:
        return f"{int(m.group(1)):02d}"
    return "Un"


def parse_attrs(s):
    d = {}
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d


def read_gff(path):
    genes, tx, tx_parent, tx_kids = {}, {}, {}, defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            ft, a = f[2], parse_attrs(f[8])
            if ft == "gene":
                genes[a.get("ID", "")] = f
            elif ft in ("mRNA", "transcript"):
                tx[a.get("ID", "")] = f
                tx_parent[a.get("ID", "")] = a.get("Parent", "")
            elif ft in CHILD_TYPES:
                tx_kids[a.get("Parent", "")].append(f)
    return genes, tx, tx_parent, tx_kids


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gff", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--longest", default=None)
    ap.add_argument("--id-map-gene", default=None)
    ap.add_argument("--id-map-transcript", default=None)
    ap.add_argument("--filter-report", default=None)
    ap.add_argument("--genome-fai", default=None,
                    help="optional .fai: also check that genes fall inside their sequence")
    args = ap.parse_args()

    errors, warns = [], []

    def bad(msg):
        errors.append(msg)
        print(f"  FAIL  {msg}")

    def note(msg):
        warns.append(msg)
        print(f"  WARN  {msg}")

    genes, tx, tx_parent, tx_kids = read_gff(args.gff)
    print(f"gff          : {args.gff}")
    print(f"genes        : {len(genes)}")
    print(f"transcripts  : {len(tx)}")

    if not genes or not tx:
        bad("no gene or mRNA features parsed - wrong file or wrong feature naming?")

    # ---- naming -------------------------------------------------------
    gene_re = re.compile(rf"^{re.escape(args.prefix)}(0[1-9]|1[0-3]|Un)G\d{{5}}00$")
    tx_re = re.compile(rf"^{re.escape(args.prefix)}(0[1-9]|1[0-3]|Un)G\d{{5}}00\.\d+$")
    bad_gene_ids = [g for g in genes if not gene_re.match(g)]
    bad_tx_ids = [t for t in tx if not tx_re.match(t)]
    if bad_gene_ids:
        bad(f"{len(bad_gene_ids)} gene ID(s) off-convention, e.g. {bad_gene_ids[:3]}")
    else:
        print(f"  ok    gene IDs all match {args.prefix}<code>G#####00")
    if bad_tx_ids:
        bad(f"{len(bad_tx_ids)} transcript ID(s) off-convention, e.g. {bad_tx_ids[:3]}")
    else:
        print(f"  ok    transcript IDs all match <gene>.<n>")

    # ---- numbering and code/seqid agreement ---------------------------
    per_code_genes = defaultdict(list)
    code_mismatch = []
    for g, f in genes.items():
        if not gene_re.match(g):
            continue
        code = gene_re.match(g).group(1)
        expect = chrom_code(f[0])
        if code != expect:
            code_mismatch.append((g, f[0]))
        per_code_genes[code].append(int(g[-7:-2]))
    if code_mismatch:
        bad(f"{len(code_mismatch)} gene(s) whose code disagrees with seqid, e.g. {code_mismatch[:3]}")
    else:
        print("  ok    gene chromosome code agrees with seqid")

    print("\n  code   genes   numbering")
    for code in sorted(per_code_genes, key=lambda c: (c == "Un", c)):
        nums = sorted(per_code_genes[code])
        n = len(nums)
        contiguous = nums == list(range(1, n + 1))
        print(f"  {code:<5} {n:>7}   {'1..' + str(n) if contiguous else 'NOT CONTIGUOUS'}")
        if not contiguous:
            dup = [x for x, c in Counter(nums).items() if c > 1]
            gaps = [i for i in range(1, max(nums) + 1) if i not in set(nums)]
            bad(f"code {code}: numbering not contiguous "
                f"(dups={dup[:5]}, first gaps={gaps[:5]})")

    # ---- transcript structure -----------------------------------------
    missing_parent = [t for t, p in tx_parent.items() if p not in genes]
    if missing_parent:
        bad(f"{len(missing_parent)} mRNA with unknown gene parent, e.g. {missing_parent[:3]}")
    else:
        print("  ok    every mRNA has an existing gene parent")

    orphans = [k for k in tx_kids if k not in tx]
    if orphans:
        bad(f"{len(orphans)} child feature group(s) point at a non-existent mRNA, e.g. {orphans[:3]}")

    no_cds = [t for t in tx if not any(c[2] == "CDS" for c in tx_kids.get(t, []))]
    if no_cds:
        bad(f"{len(no_cds)} mRNA without CDS, e.g. {no_cds[:3]}")
    else:
        print("  ok    every mRNA has at least one CDS")

    by_gene = defaultdict(list)
    for t, p in tx_parent.items():
        by_gene[p].append(t)
    suffix_bad = []
    for g, tids in by_gene.items():
        ns = sorted(int(t.rsplit(".", 1)[1]) for t in tids)
        if ns != list(range(1, len(ns) + 1)):
            suffix_bad.append((g, ns[:5]))
    if suffix_bad:
        bad(f"{len(suffix_bad)} gene(s) with non-contiguous transcript suffixes, e.g. {suffix_bad[:3]}")
    else:
        print("  ok    transcript suffixes contiguous 1..k per gene")

    gene_span_bad = []
    for g, tids in by_gene.items():
        if g not in genes:
            continue
        s = min(int(tx[t][3]) for t in tids)
        e = max(int(tx[t][4]) for t in tids)
        if (int(genes[g][3]), int(genes[g][4])) != (s, e):
            gene_span_bad.append(g)
    if gene_span_bad:
        bad(f"{len(gene_span_bad)} gene(s) whose coordinates are not the span of their "
            f"transcripts, e.g. {gene_span_bad[:3]}")
    else:
        print("  ok    gene coordinates equal the span of their transcripts")

    # ---- optional genome bounds ---------------------------------------
    if args.genome_fai:
        fai = {}
        with open(args.genome_fai) as fh:
            for line in fh:
                c = line.split("\t")
                if len(c) >= 2:
                    fai[c[0]] = int(c[1])
        out_of_bounds = [g for g, f in genes.items() if int(f[4]) > fai.get(f[0], 0)]
        if out_of_bounds:
            bad(f"{len(out_of_bounds)} gene(s) extend past the end of their sequence")
        else:
            print("  ok    all genes inside sequence bounds")

    # ---- longest GFF3 --------------------------------------------------
    if args.longest:
        l_genes, l_tx, l_parent, _ = read_gff(args.longest)
        if set(l_genes) != set(genes):
            bad(f"longest.gff3 gene set differs from genes.gff3 "
                f"(only here={len(set(l_genes) - set(genes))}, "
                f"missing={len(set(genes) - set(l_genes))})")
        per_gene = Counter(l_parent.values())
        multi = [g for g, c in per_gene.items() if c != 1]
        if multi:
            bad(f"{len(multi)} gene(s) in longest.gff3 do not have exactly one transcript, "
                f"e.g. {multi[:3]}")
        not_in_full = set(l_tx) - set(tx)
        if not_in_full:
            bad(f"{len(not_in_full)} longest transcript(s) absent from genes.gff3, "
                f"e.g. {sorted(not_in_full)[:3]}")
        if not (set(l_genes) != set(genes) or multi or not_in_full):
            print(f"  ok    longest.gff3: {len(l_genes)} genes, one transcript each, all in genes.gff3")

    # ---- ID maps -------------------------------------------------------
    if args.id_map_gene:
        seen_new, n = set(), 0
        with open(args.id_map_gene) as fh:
            next(fh, None)
            for line in fh:
                c = line.rstrip("\n").split("\t")
                if len(c) < 2:
                    continue
                n += 1
                seen_new.add(c[1])
        if seen_new != set(genes):
            bad(f"id_map.gene new_gene set differs from GFF3 "
                f"(rows={n}, unique={len(seen_new)}, gff3={len(genes)})")
        elif n != len(seen_new):
            bad(f"id_map.gene has duplicate new_gene rows ({n} rows, {len(seen_new)} unique)")
        else:
            print(f"  ok    id_map.gene matches GFF3 ({n} genes)")

    if args.id_map_transcript:
        seen_new, n = set(), 0
        with open(args.id_map_transcript) as fh:
            next(fh, None)
            for line in fh:
                c = line.rstrip("\n").split("\t")
                if len(c) < 2:
                    continue
                n += 1
                seen_new.add(c[1])
        if seen_new != set(tx):
            bad(f"id_map.transcript new_transcript set differs from GFF3 "
                f"(rows={n}, unique={len(seen_new)}, gff3={len(tx)})")
        elif n != len(seen_new):
            bad(f"id_map.transcript has duplicate rows ({n} rows, {len(seen_new)} unique)")
        else:
            print(f"  ok    id_map.transcript matches GFF3 ({n} transcripts)")

    # ---- filter report --------------------------------------------------
    if args.filter_report:
        status = Counter()
        with open(args.filter_report) as fh:
            cols = fh.readline().rstrip("\n").split("\t")
            idx = cols.index("status") if "status" in cols else None
            if idx is None:
                bad("filter report has no 'status' column")
            else:
                for line in fh:
                    c = line.rstrip("\n").split("\t")
                    if len(c) > idx:
                        status[c[idx]] += 1
        if idx is not None:
            print("  filter report: " + ", ".join(f"{k}={v}" for k, v in status.most_common()))
            if status.get("pass", 0) != len(tx):
                bad(f"filter report pass={status.get('pass', 0)} but GFF3 has {len(tx)} transcripts")

    print("\n=== summary ===")
    print(f"hard failures: {len(errors)}   warnings: {len(warns)}")
    if errors:
        for e in errors:
            print(f"  - {e}")
        return 1
    print("check_annotation PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
