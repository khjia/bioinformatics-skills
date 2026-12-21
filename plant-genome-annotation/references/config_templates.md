# Configuration Templates

## 1. EDTA-mod (`Run_EDTA.cfg`)

Key parameters for `zgtools EDTA-mod` (adjust thread counts to your server):

```ini
genome=genome.fa
EDTA_subtask_threads=32
EDTA_parallel_subtask_num=2
data_TEtrimmer_run_mode=yes
whether_only_use_TEtrimmer_unknown=yes
TEtrimmer_threads=32
RepeatMasker_threads=32
RepeatMasker_parallel_num=2
```

## 2. Multi-Genome Queue (`queue.tsv`)

Tab-delimited, no header (`NAME<TAB>GROUP<TAB>GENOME_FA<TAB>OUTDIR`):

```tsv
QY1	core	/path/to/core/QY1/01.assembly/genome.fasta	/path/to/core/QY1/02.repeat/EDTA_mod
JaloEPP558	public	/path/to/public/JaloEPP558/01.assembly/genome.fasta	/path/to/public/JaloEPP558/02.repeat/EDTA_mod
```

Launch workers on multiple servers sharing NFS:

```bash
# On 256-core server (max 3 concurrent EDTA-mod, 32x2 threads each, load < 190)
nohup bash scripts/edta_queue_worker.sh --queue-dir /path/to/edta_mod_queue \
  --cfg-tmpl /path/to/Run_EDTA.cfg --zgtools /path/to/zgtools \
  --host-tag cns2 --max-jobs 3 --max-load 190 --threads 32 \
  > /path/to/edta_mod_queue/logs/worker_cns2.log 2>&1 &

# On 128-core server (max 2 concurrent EDTA-mod, 24x2 threads each, load < 80)
nohup bash scripts/edta_queue_worker.sh --queue-dir /path/to/edta_mod_queue \
  --cfg-tmpl /path/to/Run_EDTA.cfg --zgtools /path/to/zgtools \
  --host-tag cns1 --max-jobs 2 --max-load 80 --threads 24 \
  > /path/to/edta_mod_queue/logs/worker_cns1.log 2>&1 &
```

## 3. BRAKER4 (`config.ini`)

```ini
[paths]
samples_file = samples.csv
augustus_config_path = augustus_config
busco_download_path = /path/to/busco_downloads

[containers]
braker3_image = docker://teambraker/braker3:v3.0.10
red_image = docker://quay.io/biocontainers/red:2018.09.10--h9948957_3
gffcompare_image = docker://quay.io/biocontainers/gffcompare:0.12.6--h9f5acd7_1
agat_image = docker://quay.io/biocontainers/agat:1.4.1--pl5321hdfd78af_0
barrnap_image = docker://quay.io/biocontainers/barrnap:0.9--hdfd78af_4
busco_image = docker://ezlabgva/busco:v6.0.0_cv1

[PARAMS]
fungus = 0
min_contig = 10000
use_varus = 0
skip_optimize_augustus = 0
skip_single_exon_downsampling = 0
downsampling_lambda = 2
use_dev_shm = 0
use_compleasm_hints = 1
skip_busco = 0
run_omark = 0
translation_table = 1
gc_donor = 0.001
allow_hinted_splicesites = gcag,atac
augustus_chunksize = 3000000
augustus_overlap = 500000
run_ncrna = 0
run_best_by_compleasm = 1
masking_tool = red
no_cleanup = 1

[fantasia]
enable = 0

[OMARK]

[SLURM_ARGS]
cpus_per_task = 8
mem_of_node = 256000
max_runtime = 10080
```

## 4. BRAKER4 Launch Command

```bash
snakemake --snakefile /path/to/BRAKER4/Snakefile --profile profile --unlock
snakemake --snakefile /path/to/BRAKER4/Snakefile --profile profile \
  --cores 48 --jobs 3 --rerun-incomplete > snakemake.log 2>&1
```
