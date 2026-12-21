#!/usr/bin/env bash
# Stage B: Hierarchical tiering -> GFF3 subset -> Hard ORF audit & renaming -> FASTA audit
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BRAKER_DIR=""
WORK_DIR=""
BUSCO_TABLE=""
PREFIX=""
SPECIES=""
CHR_DIGITS=2
MIN_AA=50
EXCLUDE_SEQS=""
PYTHON_BIN="python3"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --braker-dir) BRAKER_DIR="$2"; shift 2 ;;
    --work-dir) WORK_DIR="$2"; shift 2 ;;
    --busco-table) BUSCO_TABLE="$2"; shift 2 ;;
    --prefix) PREFIX="$2"; shift 2 ;;
    --species) SPECIES="$2"; shift 2 ;;
    --chr-digits) CHR_DIGITS="$2"; shift 2 ;;
    --min-aa) MIN_AA="$2"; shift 2 ;;
    --exclude-seqs) EXCLUDE_SEQS="$2"; shift 2 ;;
    --python-bin) PYTHON_BIN="$2"; shift 2 ;;
    *) echo "Unknown arg: $1" >&2; exit 1 ;;
  esac
done

if [[ -z "$BRAKER_DIR" || -z "$WORK_DIR" || -z "$BUSCO_TABLE" || -z "$PREFIX" ]]; then
  echo "Usage: $0 --braker-dir DIR --work-dir DIR --busco-table FILE --prefix PREFIX [--species NAME] [--chr-digits 2] [--min-aa 50] [--exclude-seqs '']" >&2
  exit 1
fi

EV="$WORK_DIR/01.evidence"
cd "$WORK_DIR"
export PYTHONNOUSERSITE=1

EXCL_ARG=()
[[ -n "$EXCLUDE_SEQS" ]] && EXCL_ARG=(--exclude-seqs "$EXCLUDE_SEQS")

"$PYTHON_BIN" "$SCRIPT_DIR/classify_tiers.py" \
  --gff "$BRAKER_DIR/braker.gff3" \
  --genome-masked "$BRAKER_DIR/genome_masked.fa" \
  --support "$BRAKER_DIR/gene_support.tsv" \
  --diamond "$EV"/diamond/*.tsv \
  --pfam-domtbl "$EV/pfam/pfam.domtbl" \
  --gene-counts "$EV/expr/gene_counts.txt" \
  --busco-table "$BUSCO_TABLE" \
  "${EXCL_ARG[@]}" \
  --out-dir 02.classify || exit 1

subset() {
  awk -F'\t' -v L="$1" 'BEGIN{while((getline l<L)>0)k[l]=1}
    /^#/{next}
    { id="";par=""; n=split($9,a,";"); for(i=1;i<=n;i++){ if(a[i]~/^ID=/)id=substr(a[i],4); if(a[i]~/^Parent=/)par=substr(a[i],8)} }
    $3=="gene"{g[id]=$0; order[++no]=id; next}
    $3=="transcript"||$3=="mRNA"{ if(id in k){keepg[par]=1; tx[par]=tx[par] $0 "\n"; cur[id]=par}; next}
    { if(par in k){ tx[cur[par]]=tx[cur[par]] $0 "\n"} }
    END{print "##gff-version 3"; for(i=1;i<=no;i++){id=order[i]; if(id in keepg){print g[id]; printf "%s", tx[id]}}}' "$BRAKER_DIR/braker.gff3" > "$2"
}

mkdir -p 03.sets
subset 02.classify/keep_HC.tx.lst 03.sets/HC.raw.gff3
subset 02.classify/keep_LC.tx.lst 03.sets/LC.raw.gff3
subset 02.classify/removed_TE.tx.lst 03.sets/TE.raw.gff3

for s in HC LC TE; do
  tag=G; [[ "$s" == "LC" ]] && tag=L; [[ "$s" == "TE" ]] && tag=T
  mkdir -p "04.final/$s"
  "$PYTHON_BIN" "$SCRIPT_DIR/filter_braker_utr.py" \
    --gff "03.sets/$s.raw.gff3" \
    --genome-masked "$BRAKER_DIR/genome_masked.fa" \
    --support "$BRAKER_DIR/gene_support.tsv" \
    --prefix "$PREFIX" --chr-digits "$CHR_DIGITS" --gene-tag "$tag" \
    --min-aa "$MIN_AA" --max-repeat-single-ev0 2 \
    --species "$SPECIES" --out-dir "04.final/$s" \
    --filter-report "04.final/$s/orf_report.tsv" > "04.final/$s/filter.log" 2>&1
  echo "=== $s ==="
  tail -n 25 "04.final/$s/filter.log"
  "$PYTHON_BIN" "$SCRIPT_DIR/audit_fasta.py" \
    --cds "04.final/$s/$PREFIX.cds.fa" \
    --protein "04.final/$s/$PREFIX.protein.fa" \
    --min-aa "$MIN_AA" || exit 1
done

echo "STAGEB_DONE"
