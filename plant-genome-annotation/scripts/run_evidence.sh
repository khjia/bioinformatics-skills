#!/usr/bin/env bash
# Stage A: Collect independent evidence layers (DIAMOND + Pfam-A + featureCounts)
# Note: TEsorter is intentionally omitted; TE detection uses Pfam TE domains + DIAMOND TE titles.
set -uo pipefail

BRAKER_DIR=""
WORK_DIR=""
REFSEQ_DB=""
SPROT_DB=""
PFAM_HMM=""
THREADS=32
PFAM_CHUNKS=16
DIAMOND_BIN="diamond"
HMMSEARCH_BIN="hmmsearch"
SEQKIT_BIN="seqkit"
FEATURECOUNTS_BIN="featureCounts"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --braker-dir) BRAKER_DIR="$2"; shift 2 ;;
    --work-dir) WORK_DIR="$2"; shift 2 ;;
    --refseq-db) REFSEQ_DB="$2"; shift 2 ;;
    --sprot-db) SPROT_DB="$2"; shift 2 ;;
    --pfam-hmm) PFAM_HMM="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --pfam-chunks) PFAM_CHUNKS="$2"; shift 2 ;;
    --diamond-bin) DIAMOND_BIN="$2"; shift 2 ;;
    --hmmsearch-bin) HMMSEARCH_BIN="$2"; shift 2 ;;
    --seqkit-bin) SEQKIT_BIN="$2"; shift 2 ;;
    --featurecounts-bin) FEATURECOUNTS_BIN="$2"; shift 2 ;;
    *) echo "Unknown arg: $1" >&2; exit 1 ;;
  esac
done

if [[ -z "$BRAKER_DIR" || -z "$WORK_DIR" || -z "$REFSEQ_DB" || -z "$SPROT_DB" || -z "$PFAM_HMM" ]]; then
  echo "Usage: $0 --braker-dir DIR --work-dir DIR --refseq-db DB.dmnd --sprot-db DB.dmnd --pfam-hmm Pfam-A.hmm [--threads 32]" >&2
  exit 1
fi

mkdir -p "$WORK_DIR/01.evidence"/{diamond,pfam,expr} "$WORK_DIR/logs"
cd "$WORK_DIR/01.evidence"

# Clean protein FASTA (strip trailing stop '*')
awk '/^>/{print $1;next}{gsub(/\*/,"");print}' "$BRAKER_DIR/braker.aa" > proteins.fa
echo "Input proteins: $(grep -c '^>' proteins.fa)"

# --- E1: DIAMOND blastp (close-relative RefSeq + Swiss-Prot)
(
  cd diamond
  "$DIAMOND_BIN" blastp -q ../proteins.fa -d "$REFSEQ_DB" -o refseq.tsv \
    --more-sensitive -e 1e-5 -k 10 -p "$THREADS" -b 4 -c 1 \
    -f 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore stitle > refseq.log 2>&1
  "$DIAMOND_BIN" blastp -q ../proteins.fa -d "$SPROT_DB" -o sprot.tsv \
    --more-sensitive -e 1e-5 -k 5 -p "$THREADS" -b 4 -c 1 \
    -f 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore stitle > sprot.log 2>&1
  touch done
) &

# --- E2: Pfam-A hmmsearch (parallelized across chunks)
(
  cd pfam
  "$SEQKIT_BIN" split2 -p "$PFAM_CHUNKS" -O chunks ../proteins.fa > split.log 2>&1
  ls chunks/*.fa | xargs -P "$PFAM_CHUNKS" -I{} sh -c \
    "\"$HMMSEARCH_BIN\" --cut_ga --cpu 2 --noali --domtblout {}.domtbl -o /dev/null \"$PFAM_HMM\" {}"
  cat chunks/*.domtbl | grep -v "^#" > pfam.domtbl
  touch done
) &

# --- E3: featureCounts (gene-level, exons including UTR)
(
  cd expr
  awk -F'\t' 'BEGIN{OFS="\t"} $3=="exon"{
    match($9,/transcript_id=[^;]+/); t=substr($9,RSTART+14,RLENGTH-14);
    match($9,/gene_id=[^;]+/); g=substr($9,RSTART+8,RLENGTH-8);
    if (g == "") { match($9,/Parent=[^;]+/); t=substr($9,RSTART+7,RLENGTH-7); g=t; sub(/\.t[0-9]+$/,"",g); }
    print $1,$2,"exon",$4,$5,".",$7,".","gene_id \""g"\"; transcript_id \""t"\";"
  }' "$BRAKER_DIR/braker.gff3" > exons.gtf
  ls "$BRAKER_DIR"/hisat2_aligned/*.sorted.bam > bams.txt
  "$FEATURECOUNTS_BIN" -T "$THREADS" -p --countReadPairs -B -C -s 0 -t exon -g gene_id \
    -a exons.gtf -o gene_counts.txt $(cat bams.txt) > fc_gene.log 2>&1
  touch done
) &

wait
echo "ALL_EVIDENCE_DONE $(date)"
