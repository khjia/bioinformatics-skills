#!/usr/bin/env python3
"""Standalone ORF & protein FASTA integrity auditor.

Verifies every CDS/protein pair meets publication-grade completeness:
  - matching IDs between CDS and protein FASTA
  - CDS length divisible by 3
  - ACGT only (no N or ambiguous IUPAC bases)
  - canonical ATG start codon & terminal stop codon (TAA/TAG/TGA)
  - no internal stop codons
  - protein starts with M, contains no '*' or 'X', and length >= --min-aa
Exits with code 0 iff DEFECTS == 0.
"""
import argparse
import sys
from collections import OrderedDict


def read_fa(path):
    seqs = OrderedDict()
    name, buf = None, []
    with open(path) as fh:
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cds", required=True)
    ap.add_argument("--protein", required=True)
    ap.add_argument("--min-aa", type=int, default=50)
    args = ap.parse_args()

    cds = read_fa(args.cds)
    pep = read_fa(args.protein)
    defects = []

    if set(cds.keys()) != set(pep.keys()):
        defects.append(f"id_mismatch: cds={len(cds)} pep={len(pep)}")

    stops = {"TAA", "TAG", "TGA"}
    for tid, c in cds.items():
        cu = c.upper()
        if len(cu) % 3 != 0:
            defects.append(f"{tid}:frame")
        elif any(ch not in "ACGT" for ch in cu):
            defects.append(f"{tid}:ambiguous_base")
        elif not cu.startswith("ATG"):
            defects.append(f"{tid}:no_start")
        elif cu[-3:] not in stops:
            defects.append(f"{tid}:no_stop")
        else:
            for i in range(0, len(cu) - 3, 3):
                if cu[i:i + 3] in stops:
                    defects.append(f"{tid}:internal_stop")
                    break
        p = pep.get(tid, "")
        if not p.startswith("M"):
            defects.append(f"{tid}:pep_no_M")
        if "*" in p or "X" in p:
            defects.append(f"{tid}:pep_bad_char")
        if len(p) < args.min_aa:
            defects.append(f"{tid}:too_short({len(p)})")

    print(f"AUDITED_TRANSCRIPTS={len(cds)}")
    print(f"DEFECTS={len(defects)}")
    for d in defects[:20]:
        print("  " + d)
    sys.exit(0 if not defects else 1)


if __name__ == "__main__":
    main()
