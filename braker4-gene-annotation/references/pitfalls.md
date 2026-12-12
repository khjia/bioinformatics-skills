# Pitfalls, with the numbers that exposed them

Everything here happened on the 2026 fig (*Ficus carica*) annotation: four haplotype-resolved assemblies (WHG027_A/B, WHG003_A/B), BRAKER4 with OrthoDB Viridiplantae v13.

## 1. Soft masking does not stop gene prediction inside repeats

`bedtools maskfasta` only lowercases bases. AUGUSTUS applies `probNinCoding` as a **penalty**, not a hard block, so long repeat arrays still produce ab initio single-exon "genes" — and the more degenerate the array, the more copies it emits.

Measured on the worst case: chr12 of WHG003_A, first 5 Mb, 470 predicted genes but only **77 unique proteins**; the top 30-aa prefix appeared **198 times**. Local masking was 51.5% there versus 87.7% for the same window in WHG027_A. That single chromosome accounted for most of the 003_A excess.

This is the entire justification for the `repeat_single_exon_zero_ev` filter: one CDS exon, ≥50% masked, zero extrinsic evidence. Do not "solve" it by masking harder — real single-exon genes sit in partially masked regions and would be lost.

## 2. Different gene counts with identical software is expected

Same image, same parameters, same database, and still:

| | WHG027_A | WHG027_B | WHG003_A |
|---|---|---|---|
| AUGUSTUS raw | 33,030 | 33,973 | 43,729 |
| GeneMark-ETP | 12,489 | 12,751 | 13,285 |
| BRAKER final (raw) | 27,323 | 27,909 | 33,079 |
| after filtering | 26,135 | 26,823 | 28,690 |

Cause: AUGUSTUS is **retrained per assembly** (`--species=<sample>`), and the trained parameters differ substantially — `slope_of_bandwidth` 0.05 / 0.30 / 0.46, `minwindowcount` 5 / 5 / 3, `tis_motif_memory` 3 / 3 / 2, `intterm_coding_len` 3 / 3 / 7. On top of that the assemblies differ where it matters most: chr12 is 23.63 / 23.67 / 25.73 Mb and chr13 is 25.27 / 25.13 / 29.37 Mb.

Do not respond by sharing one trained species across samples. That would make the numbers look tidy and the annotation worse. Report the assembly difference instead.

## 3. gffread never writes the terminal stop codon

`gffread -y` output has no trailing `*`, and `-S` does not change that — despite the help text, `-S` means "for `-y`, use `*` instead of `.` for the stop codon translation", which affects ambiguous stops only. This matches the lab's long-standing `Fc027.protein.fa` convention.

Consequence: auditing the protein FASTA for `no_stop` flags **100% of records**. `audit_fasta.py` therefore translates the CDS and compares sequence-by-sequence against the protein FASTA; that check is independent of gffread's output convention and gives `DEFECTS=0` on a clean set.

## 4. A loop that renames gffread output silently produces wrong filenames

```bash
for ft in cds protein transcript; do gffread ... -x "Fc003a.${ft}.fa" ...; done
```

is fine; interpolating the output basename from a variable that also appears in the input GFF name is not. A batch loop once produced `Fc003a.cds.genes.fa` because the suffix expansion landed on the wrong field — the run exited 0 and every downstream `-i` pointed at a file that did not exist. Check `grep -c '^>'` on each of the six FASTAs right after extraction (the postprocess script prints all/longest record counts).

## 5. BUSCO "all isoforms" takes `.protein.fa`, not `.protein.all.fa`

There is no `.all` file: `genes.gff3` → `protein.fa` already contains every isoform, and `longest.gff3` → `protein.longest.fa` contains one per gene. A wrong path fails fast, but the log is buried in the BUSCO output directory.

## 6. `set -e` plus `wait` kills the second half of a batch

```bash
busco ... & B1=$!
busco ... & B2=$!
wait $B1
wait $B2
```

Under `set -e`, the first failing `wait` aborts the script, so only two of four planned BUSCO runs completed and the missing summaries looked like BUSCO's fault. Always `wait $PID || echo warning` per job, and use `set -uo pipefail` without `-e` in long batch scripts.

## 7. `GeneMark-ETP/etp_data/` is a full copy of every BAM

197–201 BAMs per sample, different inodes from the source files, 1.7 TB total across four samples. It is the single largest cost of a BRAKER4 run and is useless once `results/.done` exists. Verify the source BAMs are intact, then delete it along with `GeneMark-ETP/{rnaseq,arx,data,proteins.fa}` and `output/<SAMPLE>/{proteins.fa,genome_split,augustus_tmp}` — a run directory drops from ~480 GB to ~3 GB per sample. Keep `genemark.gtf`, `genemark_supported.gtf`, `hc.gff`, `training.gtf`, `etp_config.yaml` for diagnostics.

## 8. AGAT can emit mRNA features with no children

`filter_and_rename_braker.py` reports these as `skipped_empty_agat_mrna` and excludes them from `INPUT_TRANSCRIPTS`. If the input/output transcript counts do not reconcile, check that number before suspecting the filter logic.

## 9. `gene_support.tsv` contains `NA`, not a number

Single-exon transcripts have no introns to evaluate, so `pct_introns_sup_*` is literally `NA` (exon columns are `0.0`). `float("NA")` raises `ValueError` mid-run. Guard explicitly:

```python
in_val = sup.get("pct_introns_sup_any", "NA")
ev_in = float(in_val) > 0 if in_val not in ("NA", "", "-") else False
```

Also note the file has a several-line `#` header before the column header; skip `#` lines, then take the first non-comment line as the header.

## 10. Renaming must come after filtering, and numbering depends on sequence order

If you rename first and filter afterwards, every removed gene leaves a hole and the "contiguous 1..N" convention breaks. If you sort by seqid string instead of the assembly's own sequence order (`chr1`, `chr10`, `chr2`), gene indices no longer follow the genome. The script sorts genes by `(rank of seqid in genome.fa, start, end)` and keeps one counter per chromosome code.

Non-nuclear sequences (`Pt`, `Mt1`, `Mt2`, unplaced scaffolds) all share the `Un` counter — that is intended, so `Fc003bUnG00010400` is the 104th such gene, not the 104th on Mt1.

## 11. Masked and unmasked genomes are used in different places

- **masked** — the filter, to compute the masked fraction of each CDS. Using the unmasked file makes every fraction 0 and disables filter #2 silently.
- **unmasked** — gffread, for CDS/protein/transcript extraction, so the sequences keep their original case.
- both — `preflight.py` cross-checks that they have identical sequence names, order, and lengths; a masked file built from a different assembly version otherwise passes every filename check.

## 12. Apptainer and the AUGUSTUS config directory

- Mount every data filesystem the job touches: `--apptainer-args "-B /media/nfs1 -B /media/nfs2 -B /tmp"`. A missing mount surfaces as a "file not found" deep inside a rule.
- `augustus_config_path` must point at a **writable copy** in the run directory. Retraining writes `species/<sample>/` there; the in-container copy is read-only and retraining fails at the end of a long run.
- `tmp_dir` must be on a roomy volume. Filling the root partition manifests as an unrelated-looking tool crash.

## 13. `results/.done` is the completion marker

Snakemake finishing is not proof the sample is done — check `output/<SAMPLE>/results/.done` **and** a non-empty `braker.gff3.gz`. A re-run of an already-complete sample is skipped by the sequential runner for exactly this reason. When resuming after a crash, keep `--rerun-incomplete` so Snakemake redoes the interrupted rule instead of trusting its half-written output.

## 14. Windows line endings break the shell scripts

Editing a `.sh` on Windows and copying it to the server gives `set: pipefail\r: invalid option name`, `cd: $'/path\r': No such file or directory`, and an immediate exit — the first line of the script already fails, so nothing runs. Python is forgiving about `\r\n`; bash is not.

Two defences, use both:

- `.gitattributes` in this repo pins `braker4-gene-annotation/** text eol=lf`, so a fresh clone is correct.
- after copying anything edited on Windows, check: `file script.sh` should say `ASCII text executable`, never `with CRLF line terminators`.

Symptom to recognise: a detached post-process that "started fine" but produced no `00.logs/` at all.

## Self-check before declaring a sample finished

| Check | Command | Expected |
|---|---|---|
| inputs sane | `preflight.py --samples ...` | `preflight PASSED` |
| filter outcomes | `cat 04.filter/orf_filter_report.tsv \| cut -f11 \| sort \| uniq -c` | `pass` dominates; reasons are frame/phase/short/repeat |
| FASTA counts | `grep -c '^>' *.fa` | all = transcripts, longest = genes |
| ORF integrity | `audit_fasta.py cds protein` (both sets) | `DEFECTS=0` |
| structure and naming | `check_annotation.py ...` | `check_annotation PASSED` |
| completeness | BUSCO longest and all | C ≥ 98%, F ≤ 1%, M ≤ 1.5% for a good assembly |
| genes per chromosome | table printed by `check_annotation.py` | roughly proportional to chromosome length |
