---
name: braker4-gene-annotation
description: "Plant genome structural annotation with BRAKER4 (GeneMark-ETP + AUGUSTUS + TSEBRA in Apptainer, driven by Snakemake) using RNA-seq BAMs and an OrthoDB Viridiplantae protein set, followed by complete-ORF filtering, removal of repeat-derived false-positive single-exon genes, lab-standard renaming (Fc003b01G0000100), gffread CDS/protein/transcript extraction, an independent ORF audit, and BUSCO evaluation. Use when asked 做基因注释 / 重新注释 / BRAKER 注释 / 结构注释 / 基因命名 / 过滤假基因 / BUSCO 评估, or to reproduce or extend an existing plant annotation release."
tags: [genome-annotation, BRAKER4, AUGUSTUS, GeneMark-ETP, TSEBRA, OrthoDB, BUSCO, gffread, plant, pipeline]
---

# Plant genome structural annotation with BRAKER4

One sample at a time: soft-masked genome + RNA-seq BAMs + a protein set → BRAKER4 → filter → rename → FASTA → audit → BUSCO. Every step below is the version that produced the 2026 fig (*Ficus*) release; the measured results are in [Expected output](#expected-output).

The rule that matters most: **BRAKER output is not the deliverable.** Raw `braker.gff3` contains frame-broken models and thousands of repeat-derived single-exon "genes"; shipping it unfiltered and unrenamed inflates gene counts and breaks downstream ID conventions (see [references/pitfalls.md](references/pitfalls.md)).

## Inputs

| Input | Requirement |
|---|---|
| `genome.fa` | the assembly as assembled — repeats still present as sequence, not hard-masked. Must have `.fai` |
| `genome_masked.fa` | the same assembly soft-masked (lowercase = repeat). Same sequence names and lengths as `genome.fa`, same order |
| `*.sorted.bam` | RNA-seq alignments to that assembly, each with `.bai`/`.csi`. One per library; 197–201 per sample is normal |
| protein FASTA | OrthoDB Viridiplantae v13 (`Viridiplantae.v13.fa`, 13,748,415 seqs, 413 species) |
| container | BRAKER4 release image `braker3_v3.0.10.sif` + `agat_1.4.1.sif` |
| workflow | the release's `workflow/` Snakemake tree (v0.4.0-beta), copied to `run_dir/workflow_source/` |

Soft-masking must come from the project's own repeat annotation:

```bash
bedtools maskfasta -fi genome.fa -bed TEanno.gff3 -fo genome_masked.fa
```

This only changes letter case — it does not remove sequence. AUGUSTUS treats masked bases with a penalty (`probNinCoding`), not a block, so **soft masking reduces but never eliminates repeat-derived predictions**. That is why Step 3 exists.

Prepare `samples.csv`: one row per run, colon-separated `bam_files`. Template: [templates/samples.csv.example](templates/samples.csv.example). Keep a `samples_all.csv` with all samples and let the runner extract one row per invocation — BRAKER keys its work directory off the samples file, so a file containing two rows does the wrong thing.

## Step 1 — Pre-flight

Never start a multi-day run without this; a wrong masked genome or a stale protein library is only detectable here.

```bash
python3 scripts/preflight.py --samples samples_all.csv \
    --expect-protein-db /orthodb/v13/ --skip-protein-scan
```

Checks each row: files exist, BAMs indexed, masked genome is really soft-masked (reports the lowercase fraction; fails below `--min-mask-fraction`, default 0.05), masked and plain genome agree on sequence names and lengths, no duplicate sample rows, no duplicate protein IDs. Drop `--skip-protein-scan` to also scan the 6 GB protein FASTA (adds ~2 min over NFS).

For the fig assemblies the masked genomes are 65% lowercase, 16 sequences (13 chromosomes + Pt + Mt1 + Mt2).

## Step 2 — Run BRAKER4

```bash
cp templates/config.ini run_dir/config.ini      # edit every path
bash templates/run_braker_sequential.sh run_dir WHG003_B WHG027_A ...
```

The runner writes a single-row `samples.csv`, verifies the protein library and `config.ini` point where they should, then calls Snakemake:

```bash
snakemake --snakefile workflow_source/Snakefile --cores 48 \
  --use-apptainer --apptainer-prefix .apptainer_cache \
  --apptainer-args "-B /media/nfs1 -B /media/nfs2 -B /tmp" \
  --latency-wait 120 --restart-times 1 --rerun-incomplete
```

Why these settings:

- **Sequential, never parallel.** Each sample retrains AUGUSTUS and peaks well above 100 GB RAM; 48 cores leaves the shared server usable. On a shared machine check load and free memory before starting and size `--cores` to what is actually idle.
- **`-B /tmp`** — the container needs a writable tmp; mount the host's, and point `tmp_dir` at a roomy volume, not a small root partition.
- **`augustus_config_path` must be a writable copy** inside the run dir; retraining writes new parameter files there and the in-container config is read-only.
- `skip_busco = 1` in `config.ini`: BUSCO is run afterwards on the filtered set (Step 7), not inside the workflow.
- Per-sample AUGUSTUS retraining (`--species=<sample>`) is what makes results differ between assemblies even with identical software and parameters — do not "fix" that by sharing one species across samples.

Output land in `run_dir/output/<SAMPLE>/`:

```
genome.fa  genome_masked.fa  gene_support.tsv  hintsfile.gff  software_versions.tsv
GeneMark-ETP/  results/{braker.gff3.gz, braker.gtf.gz, braker.aa.gz, gene_support.tsv,
                         software_versions.tsv, braker_report.html, .done}
```

`results/.done` is the completion marker; `software_versions.tsv` is what you cite in Methods.

## Step 3 — Filter and rename (one pass)

```bash
mkdir -p final/<SAMPLE>/bin && cp scripts/*.py final/<SAMPLE>/bin/
python3 final/<SAMPLE>/bin/filter_and_rename_braker.py \
  --gff   output/<SAMPLE>/results/braker.gff3.gz \
  --genome-masked output/<SAMPLE>/genome_masked.fa \
  --support       output/<SAMPLE>/results/gene_support.tsv \
  --prefix Fc003b --min-aa 50 --max-repeat-single-ev0 0.50 \
  --out-dir final/<SAMPLE>/05.final \
  --filter-report final/<SAMPLE>/04.filter/orf_filter_report.tsv
```

Before copying, confirm the scripts kept LF endings (`file x.py` must not say "CRLF") — a Windows edit makes every bash script fail on line 1 on the server.

Two filters, applied to every transcript:

1. **Complete ORF** — first CDS phase 0, `len(CDS) % 3 == 0`, ACGT only, `ATG` start, terminal stop, no internal stop, no `X`, ≥ 50 aa. Failing models are recorded with their reason (`nonzero_phase`, `frame`, `ambiguous_base`, `no_start`, `internal_stop`, `no_stop`, `too_short`).
2. **Repeat-derived single-exon false positive** (`repeat_single_exon_zero_ev`) — exactly one CDS exon **and** ≥ 50% of the CDS soft-masked **and** no extrinsic support at all: `pct_exons_sup_any == 0`, no supported intron, no 5′ or 3′ UTR. A single-exon model with zero evidence inside a repeat array is an artifact, not a gene; a single-exon model with any RNA-seq/protein support is kept.

Both thresholds are deliberate: 50 aa removes fragments without touching short real proteins, and 0.50 keeps partly-masked genuine loci while catching the degenerate copies that repeat arrays generate. On WHG003_B this removes 2,102 models; every sample reports its own counts.

The same script then renames by position: genes sorted by `(sequence order in genome.fa, start, end)`, numbered per chromosome code:

```
<prefix><code>G<5 digits>00          Fc003b01G0000100, Fc003b12G0231900, Fc003bUnG00010400
<gene>.<n>                           Fc003b01G0000100.1, .2, ...
<transcript>:<feature>:<index>       Fc003b01G0000100.1:CDS:1
```

`<code>` is `01`–`13` for `chr01`–`chr13`; anything else (Pt, Mt1, Mt2, unplaced) maps to `Un` with one shared counter. `prefix` follows `<Genus initial><species initial><cultivar><haplotype>`: `Fc003b` = *Ficus carica* cultivar WHG003, haplotype B.

**Renaming must happen after filtering**, otherwise numbering has holes; the script does both in one pass for exactly that reason. Genes whose every transcript was filtered disappear entirely, and gene coordinates are recomputed from the surviving transcripts.

## Step 4 — Extract sequences

```bash
cd final/<SAMPLE>/05.final
GFFREAD=/path/to/gffread; G=../../output/<SAMPLE>/genome.fa    # UNMASKED genome
$GFFREAD -g $G -x Fc003b.cds.fa                Fc003b.genes.gff3
$GFFREAD -g $G -y Fc003b.protein.fa       -S   Fc003b.genes.gff3
$GFFREAD -g $G -w Fc003b.transcript.fa         Fc003b.genes.gff3
$GFFREAD -g $G -x Fc003b.cds.longest.fa        Fc003b.longest.gff3
$GFFREAD -g $G -y Fc003b.protein.longest.fa -S Fc003b.longest.gff3
$GFFREAD -g $G -w Fc003b.transcript.longest.fa Fc003b.longest.gff3
```

Use the **unmasked** genome here: the GFF3 coordinates refer to it, and the CDS should keep its original case. gffread drops the terminal stop codon from protein output and `-S` does not change that — see the audit note below.

## Step 5 — Audit

```bash
python3 bin/audit_fasta.py Fc003b.cds.fa          Fc003b.protein.fa
python3 bin/audit_fasta.py Fc003b.cds.longest.fa  Fc003b.protein.longest.fa
```

Translates every CDS and compares it with the protein FASTA, reporting `frame / ambig / no_start / no_stop / int_stop / short / pep_mismatch`. Expected: `n=<transcripts> DEFECTS=0` for both sets.

Do **not** audit the protein FASTA alone: gffread omits the terminal stop, so every record would look like `no_stop`. Audit the translation of the CDS instead — it is independent of gffread's output convention.

## Step 6 — Structure check

```bash
python3 bin/check_annotation.py --gff Fc003b.genes.gff3 --prefix Fc003b \
  --longest Fc003b.longest.gff3 \
  --id-map-gene Fc003b.id_map.gene.tsv \
  --id-map-transcript Fc003b.id_map.transcript.tsv \
  --filter-report 04.filter/orf_filter_report.tsv \
  --genome-fai <genome.fa.fai>
```

Verifies ID format, chromosome code vs seqid, contiguous numbering per code, transcript suffix continuity, parent links, gene span = span of its transcripts, one transcript per gene in `longest.gff3`, ID-map/GFF3 concordance, and that the filter report's `pass` count equals the GFF3 transcript count. Prints the per-chromosome gene table. 12 s for a 28k-gene set.

## Step 7 — BUSCO

```bash
busco -i Fc003b.protein.longest.fa -m proteins -l embryophyta_odb12.2 \
  -o Fc003b_longest_embryophyta_odb12.2 \
  --offline --download_path /path/to/busco_downloads -c 24 --force
busco -i Fc003b.protein.fa -m proteins -l embryophyta_odb12.2 \
  -o Fc003b_all_embryophyta_odb12.2 \
  --offline --download_path /path/to/busco_downloads -c 24 --force
```

Run both: `protein.longest.fa` is the headline number, `protein.fa` (all isoforms) shows how much of the completeness comes from alternative transcripts. Two BUSCO jobs at 24 threads each fit one machine; if you background them, `wait` on each PID separately — with `set -e` a single failing `wait` aborts the rest.

All commands above are wired together in [templates/postprocess.sh](templates/postprocess.sh), which also waits for `results/.done`, so it can be launched detached right after Step 2 starts:

```bash
nohup setsid bash templates/postprocess.sh WHG003_B Fc003b run_dir >/dev/null 2>&1 &
```

It writes `00.logs/postprocess.done` or `.failed`, and every command's output goes to `00.logs/postprocess.log`.

## Expected output

`final/<SAMPLE>/05.final/` holds ten files:

```
<P>.genes.gff3  <P>.longest.gff3
<P>.id_map.gene.tsv  <P>.id_map.transcript.tsv
<P>.cds.fa  <P>.protein.fa  <P>.transcript.fa
<P>.cds.longest.fa  <P>.protein.longest.fa  <P>.transcript.longest.fa
```

Measured on four fig assemblies (BRAKER4 + OrthoDB Viridiplantae v13, `embryophyta_odb12.2`, n=1,658):

| sample | prefix | genes | transcripts | BUSCO longest | BUSCO all isoforms |
|---|---|---|---|---|---|
| WHG027_A | Fc027a | 26,135 | 32,331 | C:98.9% [S:98.3%, D:0.6%], F:0.2%, M:0.9% | C:99.0% [S:75.9%, D:23.1%], F:0.2%, M:0.8% |
| WHG027_B | Fc027b | 26,823 | 32,996 | C:98.9% [S:98.3%, D:0.6%], F:0.1%, M:1.0% | C:98.9% [S:75.6%, D:23.3%], F:0.1%, M:1.0% |
| WHG003_A | Fc003a | 28,690 | 35,448 | C:99.2% [S:98.6%, D:0.7%], F:0.0%, M:0.8% | C:99.2% [S:73.5%, D:25.7%], F:0.0%, M:0.8% |
| WHG003_B | Fc003b | 27,205 | 33,591 | C:99.2% [S:98.4%, D:0.8%], F:0.1%, M:0.8% | C:99.2% [S:75.0%, D:24.2%], F:0.1%, M:0.8% |

Filter reasons for Fc003b: `repeat_single_exon_zero_ev=2102, too_short=108, nonzero_phase=10, frame=3, no_start=2` — no internal stops and no ambiguous bases survived into the raw set from this run, but check the report rather than assuming.

Two things to expect, not to "fix":

- **B haplotypes match their own A haplotype, not each other.** A/B differences concentrate on chr12 and chr13, where the 003 assembly is 2.1 Mb and 4.1 Mb longer than 027 and less uniformly masked (chr12 0–5 Mb: 51.5% vs 87.7%). 003_A has ~2,500 more genes for that reason, not because of a pipeline error.
- **Genes per chromosome should track chromosome length.** Read the `check_annotation.py` table; a chromosome that jumps while its length does not is a masking or assembly problem, not a real result.

## Cleanup

`output/<SAMPLE>/GeneMark-ETP/etp_data/` holds a full copy of every input BAM — 1.7 TB for four samples at 197–201 BAMs each. After `results/.done`, delete `etp_data/`, `GeneMark-ETP/{rnaseq,arx,data,proteins.fa}`, `output/<SAMPLE>/{proteins.fa,genome_split,augustus_tmp}` and keep `GeneMark-ETP/{genemark.gtf,genemark_supported.gtf,hc.gff,training.gtf,etp_config.yaml}` for diagnostics. That takes a run directory from ~480 GB to ~3 GB per sample. Never delete `results/`.

## Keeping a release

Assemble one directory for downstream users rather than pointing them at the run tree:

```
annotation_release/
├── README.md                 # what each file is, software versions, BUSCO numbers
├── genome/                   # diploid assembly (+.fai) and the soft-masked per-sample FASTAs
├── repeat/                   # TEanno.gff3, TEanno.sum, TElibrary.fa
├── genes/<P>/                # the ten files above
├── busco/                    # short_summary for each set
└── filter/                   # <P>.filter_report.tsv
```

Verify with `md5sum` that the release copies equal the run-directory files before deleting anything, and never modify an already published release directory.

## References

- [references/pitfalls.md](references/pitfalls.md) — measured failure modes, with the numbers that exposed them
- `templates/config.ini`, `templates/samples.csv.example` — run configuration
- `templates/run_braker_sequential.sh`, `templates/postprocess.sh` — the two entry points
- `scripts/filter_and_rename_braker.py`, `scripts/audit_fasta.py`, `scripts/check_annotation.py`, `scripts/preflight.py`

## Citations

- Gabriel L, Brůna T, Hoff KJ, Ebel M, Lomsadze A, Borodovsky M, Stanke M. BRAKER3: fully automated genome annotation using RNA-seq and protein evidence with GeneMark-ETP, AUGUSTUS and TSEBRA. *Genome Research*. 2024;34(5):769–777. doi:10.1101/gr.278090.123
- Gabriel L, Hoff KJ, Brůna T, Borodovsky M, Stanke M. TSEBRA: transcript selector for BRAKER. *BMC Bioinformatics*. 2021;22:566. doi:10.1186/s12859-021-04482-0
- Stanke M, Diekhans M, Baertsch R, Haussler D. Using native and syntenically mapped cDNA alignments to improve de novo gene finding. *Bioinformatics*. 2008;24(5):637–644. doi:10.1093/bioinformatics/btn013
- Kuznetsov D, Tegenfeldt F, Manni M, Seppey M, Berkeley M, Kriventseva EV, Zdobnov EM. OrthoDB v11: annotation of orthologs in the widest sampling of organismal diversity. *Nucleic Acids Research*. 2023;51(D1):D445–D451. doi:10.1093/nar/gkac998
- Manni M, Berkeley MR, Seppey M, Simão FA, Zdobnov EM. BUSCO update: novel and streamlined workflows along with broader and deeper phylogenetic coverage. *Molecular Biology and Evolution*. 2021;38(10):4647–4654. doi:10.1093/molbev/msab199
- Pertea G, Pertea M. GFF utilities: GffRead and GffCompare. *F1000Research*. 2020;9:304. doi:10.12688/f1000research.23297.1

Cite the exact versions from `output/<SAMPLE>/results/software_versions.tsv`, not the generic "BRAKER4" label.
