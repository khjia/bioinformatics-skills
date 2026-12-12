#!/usr/bin/env bash
# Post-process one BRAKER4 sample: wait for completion -> filter + rename -> FASTA
# extraction -> ORF audit -> BUSCO. Safe to leave running detached; it writes
# 00.logs/postprocess.done or 00.logs/postprocess.failed.
#
#   usage: postprocess.sh <SAMPLE> <PREFIX> [RUN_DIR]
#   e.g.   nohup setsid ./postprocess.sh WHG003_B Fc003b >/dev/null 2>&1 &
#
# Environment overrides:
#   RUN_DIR       run_v13_orthodb directory        (default: 3rd argument or $PWD)
#   GFFREAD       gffread executable               (default: gffread on PATH)
#   BUSCO_BIN     directory holding busco + python (default: busco on PATH)
#   BUSCO_LINEAGE lineage name                     (default: embryophyta_odb12.2)
#   BUSCO_DL      --download_path                  (default: $HOME/busco_downloads)
#   THREADS       BUSCO threads                    (default: 24)
#   MIN_AA        protein length cutoff            (default: 50)
#   REPEAT_FRAC   masked fraction cutoff           (default: 0.50)
#   SKIP_WAIT=1   do not wait for results/.done (BRAKER already finished)
#   SKIP_BUSCO=1  stop after the structure check (useful for re-runs/tests)
set -uo pipefail

S=${1:?usage: postprocess.sh <SAMPLE> <PREFIX> [RUN_DIR]}
P=${2:?usage: postprocess.sh <SAMPLE> <PREFIX> [RUN_DIR]}
D=${3:-${RUN_DIR:-$PWD}}
D=$(cd "$D" && pwd) || exit 2

GFFREAD=${GFFREAD:-gffread}
BUSCO_BIN=${BUSCO_BIN:-}
BUSCO_LINEAGE=${BUSCO_LINEAGE:-embryophyta_odb12.2}
BUSCO_DL=${BUSCO_DL:-$HOME/busco_downloads}
THREADS=${THREADS:-24}
MIN_AA=${MIN_AA:-50}
REPEAT_FRAC=${REPEAT_FRAC:-0.50}
SKIP_WAIT=${SKIP_WAIT:-0}
SKIP_BUSCO=${SKIP_BUSCO:-0}

W=$D/final/$S
LOG=$W/00.logs/postprocess.log
mkdir -p "$W/00.logs" "$W/04.filter" "$W/05.final" "$W/06.busco"
: > "$LOG"
export PYTHONNOUSERSITE=1

say()  { echo "[$(date -Is)] $*" | tee -a "$LOG"; }
fail() { say "FAILED: $*"; echo "FAILED $(date -Is) $*" > "$W/00.logs/postprocess.failed"; exit 1; }
trap 'fail "unexpected error at line $LINENO"' ERR

if [ "$SKIP_WAIT" != "1" ]; then
  say "WAITING for $D/output/$S/results/.done"
  while [ ! -e "$D/output/$S/results/.done" ] || [ ! -s "$D/output/$S/results/braker.gff3.gz" ]; do
    sleep 300
  done
  say "BRAKER DONE marker found"
  sleep 60   # let NFS flush the last writes
fi

say "STEP 1/4 filter + rename"
python3 "$W/bin/filter_and_rename_braker.py" \
  --gff "$D/output/$S/results/braker.gff3.gz" \
  --genome-masked "$D/output/$S/genome_masked.fa" \
  --support "$D/output/$S/results/gene_support.tsv" \
  --prefix "$P" --min-aa "$MIN_AA" --max-repeat-single-ev0 "$REPEAT_FRAC" \
  --out-dir "$W/05.final" \
  --filter-report "$W/04.filter/orf_filter_report.tsv" 2>&1 | tee -a "$LOG"
[ -s "$W/05.final/$P.genes.gff3" ] || fail "filter produced no GFF3"

say "STEP 2/4 extract FASTA"
cd "$W/05.final" || fail "cd $W/05.final"
G="$D/output/$S/genome.fa"          # unmasked genome: keep case/sequence as assembled
"$GFFREAD" -g "$G" -x "$P.cds.fa"               "$P.genes.gff3"   >/dev/null 2>>"$LOG" || fail gffread-cds
"$GFFREAD" -g "$G" -y "$P.protein.fa" -S        "$P.genes.gff3"   >/dev/null 2>>"$LOG" || fail gffread-pep
"$GFFREAD" -g "$G" -w "$P.transcript.fa"        "$P.genes.gff3"   >/dev/null 2>>"$LOG" || fail gffread-tx
"$GFFREAD" -g "$G" -x "$P.cds.longest.fa"       "$P.longest.gff3" >/dev/null 2>>"$LOG" || fail gffread-cds-longest
"$GFFREAD" -g "$G" -y "$P.protein.longest.fa" -S "$P.longest.gff3" >/dev/null 2>>"$LOG" || fail gffread-pep-longest
"$GFFREAD" -g "$G" -w "$P.transcript.longest.fa" "$P.longest.gff3" >/dev/null 2>>"$LOG" || fail gffread-tx-longest
say "FASTA records: $(grep -c '^>' "$P.cds.fa") all / $(grep -c '^>' "$P.cds.longest.fa") longest"

say "STEP 3/4 ORF audit (CDS translation vs protein FASTA)"
{ echo "--- all isoforms ---"; python3 "$W/bin/audit_fasta.py" "$P.cds.fa" "$P.protein.fa"
  echo "--- longest isoform ---"; python3 "$W/bin/audit_fasta.py" "$P.cds.longest.fa" "$P.protein.longest.fa"
} 2>&1 | tee -a "$LOG"

say "STEP 3b/4 structure + naming check"
python3 "$W/bin/check_annotation.py" \
  --gff "$P.genes.gff3" --prefix "$P" \
  --longest "$P.longest.gff3" \
  --id-map-gene "$P.id_map.gene.tsv" \
  --id-map-transcript "$P.id_map.transcript.tsv" \
  --filter-report "$W/04.filter/orf_filter_report.tsv" 2>&1 | tee -a "$LOG"
[ "${PIPESTATUS[0]}" -eq 0 ] || fail "check_annotation reported failures"

if [ "$SKIP_BUSCO" = "1" ]; then
  say "STEP 4/4 BUSCO skipped (SKIP_BUSCO=1)"
  say "ALL DONE"
  echo "ALL_DONE $(date -Is)" > "$W/00.logs/postprocess.done"
  exit 0
fi

say "STEP 4/4 BUSCO"
cd "$W/06.busco" || fail "cd $W/06.busco"
if [ -n "$BUSCO_BIN" ]; then BUSCO_PY="$BUSCO_BIN/python"; BUSCO_EXE="$BUSCO_BIN/busco"
else BUSCO_PY=python; BUSCO_EXE=busco; fi
"$BUSCO_PY" "$BUSCO_EXE" \
  -i "$W/05.final/$P.protein.longest.fa" -m proteins -l "$BUSCO_LINEAGE" \
  -o "${P}_longest_${BUSCO_LINEAGE}" --offline --download_path "$BUSCO_DL" \
  -c "$THREADS" --force > busco_longest.log 2>&1 &
B1=$!
"$BUSCO_PY" "$BUSCO_EXE" \
  -i "$W/05.final/$P.protein.fa" -m proteins -l "$BUSCO_LINEAGE" \
  -o "${P}_all_${BUSCO_LINEAGE}" --offline --download_path "$BUSCO_DL" \
  -c "$THREADS" --force > busco_all.log 2>&1 &
B2=$!
# check each wait: with `set -e` the first failing wait would abort the second run
wait $B1 || say "WARNING: busco longest exited non-zero"
wait $B2 || say "WARNING: busco all exited non-zero"
for SET in longest all; do
  f="$W/06.busco/${P}_${SET}_${BUSCO_LINEAGE}/short_summary.specific.${BUSCO_LINEAGE}.${P}_${SET}_${BUSCO_LINEAGE}.txt"
  if [ -s "$f" ]; then
    say "BUSCO $SET: $(grep -E '^\s+C:' "$f" | tr -s ' ')"
  else
    say "BUSCO $SET: MISSING"
  fi
done

say "ALL DONE"
echo "ALL_DONE $(date -Is)" > "$W/00.logs/postprocess.done"
