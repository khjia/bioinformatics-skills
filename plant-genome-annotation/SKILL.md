---
name: plant-genome-annotation
description: >-
  End-to-end plant genome annotation pipeline: repeat annotation & soft-masking
  (EDTA-mod + TEtrimmer, including multi-server load-aware queues), structural
  gene prediction (BRAKER4 with RNA-seq BAMs + OrthoDB Viridiplantae +
  compleasm/BUSCO), multi-evidence hierarchical gene model filtering (HC/LC/TE
  tiering with DIAMOND + Pfam-A + featureCounts, high-copy uncharacterized
  repeat guard, isoform cleanup, hard ORF audit >=50 aa, standardized chr/Mt/Pt/Un
  renaming), independent ORF/structure/BUSCO QC, and functional annotation
  (eggNOG-mapper + DIAMOND + InterProScan + GO/KEGG integration). Use when asked
  做基因注释 / 重复注释 / EDTA / BRAKER4 / 重新注释 / 结构注释 / 过滤假基因 /
  基因命名 / BUSCO 评估 / 功能注释 / GO KEGG 注释, or to reproduce or extend a
  plant genome annotation release.
tags: [genome-annotation, EDTA, BRAKER4, AUGUSTUS, GeneMark-ETP, TSEBRA, OrthoDB, Pfam, DIAMOND, eggNOG-mapper, InterProScan, BUSCO, plant, pipeline]
---

# End-to-End Plant Genome Annotation Pipeline

One unified, publication-grade workflow covering **four stages** from raw
assembly to functionally annotated proteome:

```
Assembly FASTA
  │
  ├─ Part I   Repeat Annotation & Soft-Masking (EDTA-mod + TEtrimmer)
  ├─ Part II  Structural Gene Prediction (BRAKER4: GeneMark-ETP + AUGUSTUS + TSEBRA)
  ├─ Part III Gene Filtering, Isoform Cleanup, Renaming, Audit & BUSCO QC
  │             ├─ Standard mode (recommended): Multi-evidence HC / LC / TE tiering
  │             └─ Fast mode: Single-pass complete-ORF + repeat single-exon filter
  └─ Part IV  Functional Annotation (eggNOG-mapper + DIAMOND + InterProScan)
```

The single rule that matters most: **raw BRAKER output is not the deliverable.**
Unfiltered `braker.gff3` contains frame-broken models, TE proteins, and
thousands of repeat-derived single-exon false positives; always filter before
renaming and run independent ORF + structure + BUSCO checks (see
[references/pitfalls.md](references/pitfalls.md)).

---

## Part I — Repeat Annotation & Soft-Masking (EDTA-mod)

Use **EDTA-mod** (`zgtools EDTA-mod`, with TEtrimmer enabled for `#Unknown`
consensus curation) as the sole repeat-masking backbone. Do **not** mix HiTE
and EDTA across genomes in a pangenome study — EDTA-mod produces substantially
cleaner masking of LTR/MITE arrays and avoids tens of thousands of single-exon
TE artifacts.

1. **Single genome**:
   Configure `Run_EDTA.cfg` (see [references/config_templates.md](references/config_templates.md))
   with `data_TEtrimmer_run_mode=yes` and `whether_only_use_TEtrimmer_unknown=yes`,
   then run `zgtools EDTA-mod Run_EDTA.cfg`.
2. **Multi-genome / multi-server batch queue**:
   Prepare a tab-delimited `queue.tsv` (`NAME\tGROUP\tGENOME_FA\tOUTDIR`) and run
   [scripts/edta_queue_worker.sh](scripts/edta_queue_worker.sh) on one or more
   servers sharing NFS. Atomic `mkdir` locks prevent duplicate claims while
   respecting per-host CPU load and concurrency limits.
3. **Generate soft-masked FASTA**:
   ```bash
   python3 scripts/softmask_from_edta.py \
     --genome genome.fa \
     --edta-gff genome.fa.mod.EDTA.TEanno.gff3 \
     --out genome_masked.fa
   ```
   Soft-masking only lowercases bases. AUGUSTUS treats masked bases with a
   penalty (`probNinCoding`), not a hard block, so soft-masking reduces but
   never eliminates repeat-derived predictions.

---

## Part II — Structural Gene Prediction (BRAKER4)

### Inputs & Pre-flight

| Input | Requirement |
|---|---|
| `genome.fa` | Unmasked assembly with `.fai` |
| `genome_masked.fa` | Same assembly, EDTA soft-masked; identical seqids, lengths, and order |
| RNA-seq | Paired-end `*.sorted.bam` (with `.bai`/`.csi`) or clean FASTQs in `samples.csv` |
| Protein DB | OrthoDB `Viridiplantae` (e.g., `Viridiplantae.v13.fa`) |
| Containers | `braker3_v3.0.10.sif` + `agat_1.4.1.sif` (or BRAKER4 Apptainer config) |

Always run pre-flight before a multi-day run:

```bash
python3 scripts/preflight.py --samples samples_all.csv \
  --expect-protein-db /orthodb/v13/ --skip-protein-scan
```

### Run BRAKER4

```bash
cp templates/config.ini run_dir/config.ini      # edit paths
bash templates/run_braker_sequential.sh run_dir SAMPLE1 SAMPLE2 ...
```

Key operational rules (see [references/pitfalls.md](references/pitfalls.md)):
- **Sequential, never parallel per heavy sample**: each sample retrains AUGUSTUS
  (`--species=<sample>`) and can exceed 100 GB RAM. Do not share one trained
  species across assemblies.
- **`augustus_config_path` must be a writable copy** inside `run_dir` (container
  config is read-only).
- Mount all storage volumes and host `/tmp` (`--apptainer-args "-B /media/nfs1 -B /media/nfs2 -B /tmp"`).
- Use built-in StringTie-2 UTR annotation (`braker_utr.gtf` / `braker.gff3`); a
  separate PASA pass is optional.
- Completion marker: `results/.done` (and non-empty `braker.gff3[.gz]`). Keep
  `software_versions.tsv` for Methods citations.
- **Disk cleanup after `.done`**: `GeneMark-ETP/etp_data/` copies every input
  BAM (~480 GB/sample). Delete `etp_data/`, `GeneMark-ETP/{rnaseq,arx,data,proteins.fa}`,
  and `output/<SAMPLE>/{proteins.fa,genome_split,augustus_tmp}`; never delete `results/`.

---

## Part III — Gene Model Filtering, Isoform Cleanup, Renaming & QC

Two filtering modes are supported:
- **Standard mode (recommended for publication & pangenomes)**: Multi-evidence
  hierarchical tiering (`HC` / `LC` / `TE` / `REMOVE`) using DIAMOND + Pfam-A +
  `featureCounts` + BUSCO. Preserves conserved low-copy single-exon genes while
  removing TE proteins, repeat fragments, and rDNA/satellite artifacts.
- **Fast mode**: Single-pass `scripts/filter_and_rename_braker.py` (complete ORF
  + repeat single-exon zero-evidence filter) when external databases are not
  used.

### Stage A — Independent Evidence Collection (Standard Mode)

Run [scripts/run_evidence.sh](scripts/run_evidence.sh) in parallel across three
independent evidence layers (TEsorter is intentionally **omitted**; TE detection
uses Pfam TE domains + DIAMOND TE titles):

```bash
bash scripts/run_evidence.sh \
  --braker-dir /path/to/braker4/output/sample \
  --work-dir /path/to/final_filter \
  --refseq-db /path/to/plant_refseq.dmnd \
  --sprot-db /path/to/uniprot_sprot.dmnd \
  --pfam-hmm /path/to/Pfam-A.hmm \
  --threads 32
```

1. **DIAMOND `blastp`** (`--more-sensitive -e 1e-5`) against close-relative/plant
   RefSeq (`-k 10`) and UniProtKB/Swiss-Prot (`-k 5`).
2. **Pfam-A `hmmsearch`** (`--cut_ga`, 16 parallel chunks via `seqkit split2`).
3. **`featureCounts`** (`-p --countReadPairs -B -C -s 0 -t exon -g gene_id`)
   across all paired-end RNA-seq BAMs to compute per-gene `max_tpm`.

### Stage B — Hierarchical Tiering, Isoform Filter, Hard ORF Audit & Renaming

Run [scripts/run_stageB.sh](scripts/run_stageB.sh):

```bash
bash scripts/run_stageB.sh \
  --braker-dir /path/to/braker4/output/sample \
  --work-dir /path/to/final_filter \
  --busco-table /path/to/busco/full_table.tsv \
  --prefix Pvzbb --chr-digits 2 --min-aa 50 \
  --species "Phaseolus vulgaris"
```

#### Decision rules (`scripts/classify_tiers.py`)
- **Organelles (`Mt`, `Pt`)**: retained by default (pass `--exclude-seqs Mt,Pt`
  only if nuclear-only output is explicitly required).
- **High-copy uncharacterized guard**: any `uncharacterized`/`hypothetical`
  reference protein hit by **> 10 distinct genes** is excluded from homology
  rescue (blocks rDNA / tandem-repeat arrays misannotated in RefSeq).
- **TE tier (`T`)**: Pfam TE domain or top DIAMOND hit is TE, **unless**
  protected by a BUSCO hit or named strong non-TE homology (`E ≤ 1e-10`,
  `qcov ≥ 0.50`, `scov ≥ 0.50`), preserving domesticated TE genes (*FAR1/FHY3*,
  *MUSTANG*, *DAYSLEEPER*).
- **REMOVE**:
  - Repeat single-exon (or multi-exon) with zero hints/UTR, `masked_frac ≥ 0.50`,
    and no BUSCO / conserved homology / non-TE Pfam protection;
  - Short single-exon (`CDS < 300 bp`) with no non-TE homology, no non-TE Pfam,
    `max_tpm < 1.0`, and not BUSCO.
- **High-confidence (`HC`, tag `G`)** — satisfies at least one:
  1. BUSCO hit;
  2. Named strong non-TE homology (`E ≤ 1e-10`, `qcov ≥ 0.50`, `scov ≥ 0.50`);
  3. Conserved non-TE homology (low-copy `uncharacterized` allowed, `≤ 10` loci);
  4. Multi-exon with `≥ 1` RNA-seq/protein-supported intron;
  5. Non-TE Pfam domain;
  6. Single-exon with `max_tpm ≥ 2.0` and exon hint or UTR.
- **Low-confidence (`LC`, tag `L`)**: remaining models, archived separately.
- **Isoform filtering**: representative = highest tier, longest CDS; secondary
  isoforms kept only if multi-exon, **100% RNA-seq intron support**, and unique
  intron chain & CDS coordinates.
- **Fusion / split review**: `02.classify/fusion_candidates.tsv` and
  `split_candidates.tsv` are written automatically for manual inspection (never
  auto-edited).

#### Hard ORF Audit & Standardized Renaming (`scripts/filter_braker_utr.py`)
Applied **after** filtering so numbering has no holes:
- Enforces: first CDS `phase == 0`, `len(CDS) % 3 == 0`, `ACGT` only (no `N`),
  `ATG` start, terminal stop, no internal stop, protein **≥ 50 aa**.
- Standardized IDs sorted by assembly order and genomic start:
  - Nuclear: `<prefix><chr>G<5-digit>00` (e.g., `Pvzbb01G0000100.1`)
  - Organelles & unplaced: `<prefix>MtG...`, `<prefix>PtG...`, `<prefix>UnG...`
  - Tiers: `G` (HC), `L` (LC), `T` (TE).

### Final Structural QC

1. **Independent ORF audit** (never audit `gffread` protein FASTA alone;
   `gffread -y` strips terminal stop codons):
   ```bash
   python3 scripts/audit_fasta.py --cds 04.final/HC/Pvzbb.cds.fa --protein 04.final/HC/Pvzbb.protein.fa --min-aa 50
   ```
   Expected: `DEFECTS=0`.
2. **GFF3 & ID structure check**:
   ```bash
   python3 scripts/check_annotation.py --gff Pvzbb.genes.gff3 --prefix Pvzbb \
     --longest Pvzbb.longest.gff3 --id-map-gene Pvzbb.id_map.gene.tsv \
     --id-map-transcript Pvzbb.id_map.transcript.tsv --genome-fai genome.fa.fai
   ```
3. **Protein BUSCO** (always execute in local `/tmp` to avoid NFS races):
   ```bash
   bash scripts/run_busco_qc.sh \
     --protein 04.final/HC/Pvzbb.protein.longest.fa \
     --lineage fabales_odb12 --busco-db /path/to/busco_downloads \
     --out-dir 05.qc/busco --threads 32
   ```
   Expected: HC Complete BUSCO matches raw BRAKER4 Complete BUSCO (0% loss).

---

## Part IV — Functional Annotation (eggNOG-mapper + DIAMOND + InterProScan)

Run reproducible functional annotation on the **final HC representative
proteome** (`<prefix>.protein.longest.fa`; use `<prefix>.protein.fa` only when
isoform-level annotation is requested). Preserve original gene/protein IDs and
every method's raw outputs.

Before launching, inventory tool versions, local DB versions/paths, free space,
CPU/memory, input counts, and duplicate IDs. Prefer already-installed databases;
set `PYTHONNOUSERSITE=1` if user-site packages shadow Conda.

### 1. Orthology, GO & KEGG with eggNOG-mapper

```bash
emapper.py \
  -i "$PROTEINS" --itype proteins -m diamond --sensmode sensitive \
  --data_dir "$EGGNOG_DATA" --cpu "$THREADS" \
  --output "$SAMPLE" --output_dir "$OUT/eggnog"
```

Keep `.emapper.annotations` and the run log. A blank field means unassigned by
that method, not absence of biological function.

### 2. Sequence Similarity with DIAMOND

Search each requested database separately (typical plant panel: Swiss-Prot,
TrEMBL, NCBI NR, *Arabidopsis thaliana* TAIR, and close-relative RefSeq):

```bash
diamond blastp \
  --query "$PROTEINS" --db "$DIAMOND_DB" --out "$RAW_TSV" \
  --evalue 1e-5 --id 30 --max-target-seqs 25 --sensitive \
  --threads "$THREADS" \
  --outfmt 6 qseqid sseqid pident length mismatch gapopen \
    qstart qend sstart send evalue bitscore qlen slen stitle

python3 scripts/select_best_diamond_hits.py \
  --input "$RAW_TSV" --output "$BEST_TSV" --database "$DATABASE_NAME"
```

Applies strict `pident > 30` and `evalue < 1e-5` (customizable via
`--min-identity` / `--max-evalue`), picking one best passing hit per query by
highest bitscore (ties: lower E-value, higher identity) while keeping raw hits.

### 3. Conserved Domains & Signatures with InterProScan

Check installed member databases first (Pfam, PRINTS, SMART, PANTHER, CDD, etc.)
and run locally with `-dp` (disable pre-calculated lookup):

```bash
interproscan.sh \
  -i "$PROTEINS" -b "$OUT/interproscan/$SAMPLE" -f TSV \
  -goterms -iprlookup -pa -cpu "$THREADS" -dp
```

### 4. Integration & Reporting Rules

- Directory layout per sample: `eggnog/`, `diamond/raw_hits/`,
  `diamond/best_hits/`, `interproscan/`, `logs/`, plus a manifest recording
  commands, software/DB versions, thresholds, input FASTA checksum, and date.
- Build one integrated per-gene table with **separate columns per evidence
  source**; never collapse conflicting hits into one unsupported label and
  never overwrite the source GFF3 or FASTA.
- For diploid/phased assemblies, combined A+B proteomes are fine when IDs are
  unique; differing best hits between alleles are normal database-dependent
  outcomes, not duplication errors.
- Report per-method coverage counts (eggNOG ortholog, GO, KEGG, per-DB DIAMOND,
  InterPro/domain/GO/pathway) and clearly distinguish computational evidence
  from experimental validation.

---

## Measured Benchmarks

| Release | Assembly | Mode | HC Genes | HC Transcripts | Single-Exon | Protein BUSCO (longest) |
|---|---|---|---:|---:|---:|---|
| *Phaseolus vulgaris* `Pv25_08` (`Pvzbb`) | T2T (11 chr + Mt + Pt) | Standard (EDTA-mod + multi-evidence) | 28,041 | 33,704 | 26.4% | `fabales_odb12`: **99.1%** (7,775 C, 0 loss) |
| *Ficus carica* `WHG003_B` (`Fc003b`) | Haplotype-resolved | Fast (EDTA + ORF/repeat) | 27,205 | 33,591 | — | `embryophyta_odb12.2`: **99.2%** |
| *Ficus carica* `WHG027_A` (`Fc027a`) | Haplotype-resolved | Fast (EDTA + ORF/repeat) | 26,135 | 32,331 | — | `embryophyta_odb12.2`: **98.9%** |

---

## References & Citations

- [references/pitfalls.md](references/pitfalls.md) — 19 measured failure modes & pre-delivery checklist
- [references/config_templates.md](references/config_templates.md) — EDTA-mod, queue, and BRAKER4 config templates
- [references/methods_template.md](references/methods_template.md) — Ready-to-use EN & ZH Materials & Methods
- Cite exact versions from `software_versions.tsv` and database releases:
  - Ou S et al. EDTA. *Genome Biology*. 2019;20:275.
  - Qian J et al. TEtrimmer. *Nature Communications*. 2025.
  - Gabriel L et al. BRAKER3/TSEBRA. *Genome Research*. 2024;34(5):769–777.
  - Buchfink B et al. DIAMOND. *Nature Methods*. 2021;18:366–368.
  - Cantalapiedra CP et al. eggNOG-mapper v2. *MBE*. 2021;38(12):5825–5829.
  - Jones P et al. InterProScan 5. *Bioinformatics*. 2014;30(9):1236–1240.
  - Manni M et al. BUSCO v5/v6. *MBE*. 2021;38(10):4647–4654.
