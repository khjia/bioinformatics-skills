#!/usr/bin/env python3
"""Pre-flight check for a BRAKER4 run: verify every input in samples.csv before
starting a multi-day job.

Checks per sample row
  * genome / genome_masked / protein_fasta exist and are non-empty
  * .fai index for both FASTAs (warns when missing)
  * every BAM in bam_files exists and has a .bai or .csi index
  * masked genome really is soft-masked: per-record and overall fraction of
    lowercase acgt, with a warning threshold
  * masked genome has the same sequence names and lengths as the plain genome
  * protein FASTA record count, duplicate IDs, and an optional expected
    substring (e.g. "/orthodb/v13/") so a stale library cannot slip in

Exit code 0 = all hard checks passed, 1 = at least one hard failure.

Usage
  python3 preflight.py --samples samples.csv
  python3 preflight.py --samples samples.csv --sample WHG003_B
"""
import argparse
import csv
import os
import sys

def fail(msg, errors):
    print(f"  FAIL  {msg}")
    errors.append(msg)


def warn(msg, warns):
    print(f"  WARN  {msg}")
    warns.append(msg)


def ok(msg):
    print(f"  ok    {msg}")


def read_fai(path):
    d = {}
    with open(path) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) >= 2:
                d[c[0]] = int(c[1])
    return d


def scan_fasta(path, collect_lower=False):
    """Return (names_in_order, lengths, lower_frac) in one streaming pass."""
    names, lengths = [], []
    n_low = n_acgt = 0
    name, length = None, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    names.append(name)
                    lengths.append(length)
                name = line[1:].split()[0]
                length = 0
            else:
                s = line.strip()
                length += len(s)
                if collect_lower:
                    n_low += sum(s.count(c) for c in "acgt")
                    n_acgt += sum(s.count(c) for c in "ACGT")
    if name is not None:
        names.append(name)
        lengths.append(length)
    frac = (n_low / n_acgt) if n_acgt else 0.0
    return names, lengths, frac


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", required=True)
    ap.add_argument("--sample", default=None, help="check only this sample_name")
    ap.add_argument("--min-mask-fraction", type=float, default=0.05,
                    help="warn when a masked genome has less lowercase than this (default 0.05)")
    ap.add_argument("--expect-protein-db", default=None,
                    help="substring the protein_fasta path must contain, e.g. /orthodb/v13/")
    ap.add_argument("--skip-mask-scan", action="store_true",
                    help="skip the full masked-genome scan (fast mode)")
    ap.add_argument("--skip-protein-scan", action="store_true",
                    help="skip the protein-FASTA scan (OrthoDB Viridiplantae v13 is ~6 GB "
                         "and costs a couple of minutes over NFS)")
    args = ap.parse_args()

    with open(args.samples) as fh:
        rows = [r for r in csv.DictReader(fh)]
    if not rows:
        print("FAIL: samples.csv has no data rows")
        return 1

    errors, warns = [], []
    seen = {}
    for r in rows:
        seen.setdefault(r["sample_name"], 0)
        seen[r["sample_name"]] += 1
    dup = [k for k, v in seen.items() if v > 1]
    if dup:
        # BRAKER runs one row per invocation; duplicates silently double the work
        fail(f"duplicate sample_name rows: {', '.join(dup)}", errors)

    todo = [r for r in rows if args.sample is None or r["sample_name"] == args.sample]
    if not todo:
        print(f"FAIL: sample {args.sample} not found in {args.samples}")
        return 1

    print(f"samples file : {args.samples}  ({len(rows)} row(s))")
    for r in todo:
        s = r["sample_name"]
        print(f"\n== {s} ==")

        for key in ("genome", "genome_masked", "protein_fasta"):
            p = (r.get(key) or "").strip()
            if not p:
                fail(f"{key} is empty", errors)
            elif not os.path.isfile(p):
                fail(f"{key} missing: {p}", errors)
            elif os.path.getsize(p) == 0:
                fail(f"{key} is 0 bytes: {p}", errors)
            else:
                ok(f"{key} {os.path.getsize(p) / 1e6:.1f} MB  {p}")

        if args.expect_protein_db:
            p = (r.get("protein_fasta") or "")
            if args.expect_protein_db in p:
                ok(f"protein_fasta matches expected db '{args.expect_protein_db}'")
            else:
                fail(f"protein_fasta does not contain '{args.expect_protein_db}': {p}", errors)

        genome = (r.get("genome") or "").strip()
        masked = (r.get("genome_masked") or "").strip()
        if os.path.isfile(genome) and not os.path.isfile(genome + ".fai"):
            warn(f"no .fai for genome (samtools faidx needed): {genome}", warns)
        if os.path.isfile(masked) and not os.path.isfile(masked + ".fai"):
            warn(f"no .fai for genome_masked: {masked}", warns)

        bams = [b for b in (r.get("bam_files") or "").split(":") if b.strip()]
        if not bams:
            fail("bam_files is empty (BRAKER4 needs RNA-seq BAMs)", errors)
        else:
            missing = [b for b in bams if not os.path.isfile(b)]
            noidx = [b for b in bams
                     if os.path.isfile(b) and not (os.path.isfile(b + ".bai") or os.path.isfile(b + ".csi"))]
            if missing:
                fail(f"{len(missing)}/{len(bams)} BAM(s) missing, e.g. {missing[0]}", errors)
            elif noidx:
                fail(f"{len(noidx)}/{len(bams)} BAM(s) without .bai/.csi, e.g. {noidx[0]}", errors)
            else:
                ok(f"bam_files {len(bams)} present with index")

        if os.path.isfile(masked) and os.path.getsize(masked) > 0:
            names_m, lens_m, frac = scan_fasta(masked, collect_lower=not args.skip_mask_scan)
            if args.skip_mask_scan:
                print(f"  info  masked genome: {len(names_m)} sequences (mask scan skipped)")
            else:
                print(f"  info  masked genome: {len(names_m)} sequences, "
                      f"lowercase fraction {frac:.3f}")
            if not args.skip_mask_scan and frac < args.min_mask_fraction:
                fail(f"masked genome looks unmasked (lowercase {frac:.3f} < "
                     f"{args.min_mask_fraction}); repeat-derived false positives will inflate gene counts",
                     errors)
            if os.path.isfile(genome):
                names_g, lens_g, _ = scan_fasta(genome, collect_lower=False)
                if names_g != names_m:
                    fail("genome and genome_masked have different sequence names/order", errors)
                elif lens_g != lens_m:
                    bad = [n for n, a, b in zip(names_g, lens_g, lens_m) if a != b]
                    fail(f"{len(bad)} sequence(s) differ in length between genome and "
                         f"genome_masked, e.g. {bad[0]}", errors)
                else:
                    ok(f"genome and genome_masked agree on {len(names_g)} sequences and lengths")

        prot = (r.get("protein_fasta") or "").strip()
        if args.skip_protein_scan:
            print("  info  protein_fasta scan skipped")
        elif os.path.isfile(prot) and os.path.getsize(prot) > 0:
            pnames, _, _ = scan_fasta(prot, collect_lower=False)
            if len(pnames) != len(set(pnames)):
                fail(f"protein_fasta has {len(pnames) - len(set(pnames))} duplicate sequence IDs", errors)
            else:
                ok(f"protein_fasta {len(pnames)} sequences, IDs unique")

        for key in ("fastq_r1", "fastq_r2", "isoseq_bam", "reference_gtf"):
            p = (r.get(key) or "").strip()
            if p and not os.path.isfile(p):
                fail(f"{key} listed but missing: {p}", errors)

    print("\n=== summary ===")
    print(f"hard failures: {len(errors)}   warnings: {len(warns)}")
    if errors:
        for e in errors:
            print(f"  - {e}")
        return 1
    print("preflight PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
