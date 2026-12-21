# Pitfalls, with the numbers that exposed them

Measured failure modes from both the 2026 fig (*Ficus carica*, 4 haplotype
assemblies) and common bean (*Phaseolus vulgaris*, T2T `Pv25_08` / pangenome)
annotation releases.

## 1. Soft masking does not stop gene prediction inside repeats

`bedtools maskfasta` / `softmask_from_edta.py` only lowercases bases. AUGUSTUS
applies `probNinCoding` as a **penalty**, not a hard block, so long repeat
arrays still produce ab initio single-exon "genes".

Measured on fig `WHG003_A` chr12 (first 5 Mb): 470 predicted genes but only
**77 unique proteins**; the top 30-aa prefix appeared **198 times** (local
masking 51.5% vs 87.7% in `WHG027_A`). Never "solve" this by hard-masking —
use the `repeat_single_exon_zero_ev` filter instead.

## 2. Different gene counts with identical software is expected

Same image, same parameters, same DB, yet fig WHG027_A / WHG027_B / WHG003_A
produced 26,135 / 26,823 / 28,690 filtered genes because AUGUSTUS is retrained
per assembly (`--species=<sample>`) and repeat-rich chromosomes differ in
length. Never share one trained species across assemblies.

## 3. gffread never writes the terminal stop codon

`gffread -y` strips the trailing `*` even with `-S`. Auditing protein FASTA
alone for `no_stop` flags 100% of records. Always run `audit_fasta.py` on the
CDS + protein pair (translating CDS independently).

## 4. A loop that renames gffread output silently produces wrong filenames

Check `grep -c '^>'` on all six FASTAs right after extraction.

## 5. BUSCO "all isoforms" takes `.protein.fa`, not `.protein.all.fa`

`genes.gff3` → `protein.fa` already holds all isoforms; `longest.gff3` →
`protein.longest.fa` holds one per gene.

## 6. `set -e` plus `wait` kills the second half of a batch

In long batch scripts use `set -uo pipefail` without `-e` and `wait $PID || echo warning` per job.

## 7. `GeneMark-ETP/etp_data/` is a full copy of every BAM

197–201 BAMs per sample = ~480 GB/sample (~1.7 TB across 4 samples). After
`results/.done`, delete `etp_data/`, `GeneMark-ETP/{rnaseq,arx,data,proteins.fa}`,
and `output/<SAMPLE>/{proteins.fa,genome_split,augustus_tmp}` (keeps ~3 GB/sample).
Never delete `results/`.

## 8. AGAT can emit mRNA features with no children

Excluded automatically and reported as `skipped_no_CDS` / `skipped_empty_agat_mrna`.

## 9. `gene_support.tsv` contains `NA`, not a number

Single-exon transcripts have literal `NA` for `pct_introns_sup_*` and `#`
comment header lines. Always guard before calling `float()`.

## 10. Renaming must come after filtering, and numbering depends on sequence order

Renaming before filtering leaves holes in `1..N`. Sort by `(rank in genome.fa, start, end)`.

## 11. Masked and unmasked genomes are used in different places

- **masked** — filtering (`masked_frac` calculation). Using unmasked silently disables repeat filtering.
- **unmasked** — `gffread` extraction so CDS keeps uppercase.
- `preflight.py` verifies identical seqids, order, and lengths between the two.

## 12. Apptainer and the AUGUSTUS config directory

Mount all data volumes + `/tmp` (`-B /media/nfs1 -B /media/nfs2 -B /tmp`), and
point `augustus_config_path` to a **writable copy** in `run_dir`.

## 13. `results/.done` is the completion marker

Always check `results/.done` AND non-empty `braker.gff3[.gz]`; keep
`--rerun-incomplete` when resuming.

## 14. Windows line endings break shell scripts

Editing `.sh` on Windows adds CRLF and causes immediate `set: pipefail\r`
failures on Linux. `.gitattributes` pins `plant-genome-annotation/** text eol=lf`;
verify with `file script.sh` before running on Linux.

## 15. Do not mix HiTE and EDTA repeat libraries

On *Phaseolus vulgaris* `Pv25_08`, HiTE + `nrTEplants` missed ~59.4 Mb of
LTR/Gypsy, Copia, and MITE regions that EDTA masked, inflating raw BRAKER4
predictions from 35,329 to 41,070 (+5,741 extra predictions, 93.9% short
single-exon repeats). Standardize on **EDTA-mod + TEtrimmer** across the entire
project.

## 16. High-copy `uncharacterized` RefSeq proteins leak rDNA/satellite arrays

Allowing `uncharacterized/hypothetical` DIAMOND hits into HC rescue recovers
~960 genuine conserved single-exon genes, **but** public RefSeq contains
rDNA/tandem-repeat fragments mislabeled as `uncharacterized protein` (e.g.,
single `XP_050902564.1` hit 716 loci on `chr10`). `classify_tiers.py` blocks
any uninformative subject hit by **> 10 distinct genes** (`high_copy_unchar`),
eliminating >1,000 repeat artifacts while keeping true low-copy conserved genes.

## 17. Run protein BUSCO in local `/tmp`, not directly on NFS

Running BUSCO directly on an NFS working directory intermittently crashes with
missing intermediate HMM files. `scripts/run_busco_qc.sh` runs BUSCO inside
`/tmp/busco_<sample>_$$` and copies `short_summary*` and `full_table.tsv` back
to NFS on exit.

## 18. Organelle (`Mt`, `Pt`) retention and naming

If the assembly includes `Mt` and `Pt` contigs, keep them in the main pipeline
rather than dropping them silently. `filter_braker_utr.py` assigns dedicated
prefixes `<prefix>MtG...` and `<prefix>PtG...` (separate from `<prefix>UnG...`
for unplaced nuclear scaffolds).

## 19. Functional annotation: preserve raw IDs and check `PYTHONNOUSERSITE=1`

- Never overwrite the source GFF3/FASTA or collapse conflicting DIAMOND /
  eggNOG / InterProScan hits into one label.
- Set `PYTHONNOUSERSITE=1` when user-site packages shadow the Conda environment.
- Always pass `-dp` to `interproscan.sh` on offline/HPC nodes to disable remote
  pre-calculated lookup.

---

## Pre-Delivery Self-Check

| Check | Command | Expected |
|---|---|---|
| Inputs sane | `preflight.py --samples ...` | `preflight PASSED` |
| FASTA counts | `grep -c '^>' *.fa` | `all = transcripts`, `longest = genes` |
| ORF integrity | `audit_fasta.py --cds ... --protein ... --min-aa 50` | `DEFECTS=0` |
| Structure & naming | `check_annotation.py ...` | `check_annotation PASSED` |
| Completeness | `run_busco_qc.sh` (longest & all) | HC Complete BUSCO = Raw Complete BUSCO (0 loss) |
| Genes per chrom | `filter_braker_utr.py` / `check_annotation.py` table | Roughly proportional to chromosome length |
| Functional coverage | Integrated per-gene summary | Original IDs preserved; per-DB counts + versions logged |
