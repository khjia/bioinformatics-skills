#!/usr/bin/env python3
"""Soft-mask a genome FASTA using EDTA repeat annotation GFF3 (or BED).

Merges overlapping/adjacent repeat intervals per sequence and lowercases
masked bases while preserving sequence order and headers.
"""
import argparse
import gzip
from collections import OrderedDict, defaultdict


def open_any(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def read_fasta(path):
    seqs = OrderedDict()
    name, buf = None, []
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


def merge_intervals(iv):
    if not iv:
        return []
    iv.sort()
    out = [list(iv[0])]
    for s, e in iv[1:]:
        if s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def main():
    ap = argparse.ArgumentParser(description="Soft-mask genome FASTA from EDTA GFF3 or BED")
    ap.add_argument("--genome", required=True, help="Input genome FASTA (.fa/.fasta[.gz])")
    ap.add_argument("--edta-gff", default="", help="EDTA TEanno GFF3 file")
    ap.add_argument("--bed", default="", help="Alternative 0-based BED file of repeat intervals")
    ap.add_argument("--out", required=True, help="Output soft-masked FASTA")
    ap.add_argument("--line-width", type=int, default=80)
    args = ap.parse_args()

    if not args.edta_gff and not args.bed:
        ap.error("Provide either --edta-gff or --bed")

    intervals = defaultdict(list)
    if args.edta_gff:
        with open_any(args.edta_gff) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 5:
                    continue
                s, e = int(f[3]) - 1, int(f[4])
                if e > s >= 0:
                    intervals[f[0]].append((s, e))
    if args.bed:
        with open_any(args.bed) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 3:
                    continue
                s, e = int(f[1]), int(f[2])
                if e > s >= 0:
                    intervals[f[0]].append((s, e))

    genome = read_fasta(args.genome)
    total_bp = 0
    masked_bp = 0
    total_iv = 0

    with open(args.out, "w") as out:
        for seqid, seq in genome.items():
            arr = bytearray(seq.upper().encode("ascii"))
            L = len(arr)
            total_bp += L
            merged = merge_intervals(intervals.get(seqid, []))
            total_iv += len(merged)
            for s, e in merged:
                s = max(0, s)
                e = min(L, e)
                if e > s:
                    arr[s:e] = arr[s:e].lower()
                    masked_bp += (e - s)
            out.write(f">{seqid}\n")
            s_out = arr.decode("ascii")
            w = args.line_width
            for i in range(0, L, w):
                out.write(s_out[i:i + w] + "\n")

    pct = 100.0 * masked_bp / total_bp if total_bp else 0.0
    print(f"Sequences: {len(genome)}")
    print(f"Merged repeat intervals: {total_iv}")
    print(f"Masked bases: {masked_bp:,} / {total_bp:,} ({pct:.2f}%)")


if __name__ == "__main__":
    main()
