#!/usr/bin/env bash
# Run BRAKER4 (Apptainer + Snakemake) for several assemblies one after another.
# Sequential on purpose: each sample needs ~48 cores and a lot of RAM, and
# AUGUSTUS retraining is per sample, so parallel runs only fight each other.
#
#   usage: run_braker_sequential.sh <RUN_DIR> <SAMPLE> [<SAMPLE> ...]
#
# Expects in <RUN_DIR>:
#   samples_all.csv   sample metadata, one row per sample (see samples.csv.example)
#   samples.csv       generated per sample from samples_all.csv (overwritten)
#   config.ini        paths + container images (see config.ini)
#   workflow_source/  the BRAKER4 Snakemake workflow (shipped with the release)
#   augustus_config/  writable copy of the AUGUSTUS config (retraining writes here)
#
# Environment overrides:
#   PROTEIN_DB     expected OrthoDB FASTA path    (default: whatever samples_all.csv says)
#   CORES          snakemake --cores              (default: 48)
#   APPTAINER_ARGS bind mounts                    (default: -B /media/nfs1 -B /media/nfs2 -B /tmp)
set -uo pipefail

D=${1:?usage: run_braker_sequential.sh <RUN_DIR> <SAMPLE> [<SAMPLE> ...]}
shift
SAMPLES=("$@")
[ "${#SAMPLES[@]}" -gt 0 ] || { echo "no samples given"; exit 2; }
D=$(cd "$D" && pwd) || exit 2

SAMPLES_ALL="$D/samples_all.csv"
SNAKEFILE="$D/workflow_source/Snakefile"
CORES=${CORES:-48}
APPTAINER_ARGS=${APPTAINER_ARGS:-"-B /media/nfs1 -B /media/nfs2 -B /tmp"}

cd "$D" || exit 2
[[ -s "$SAMPLES_ALL"   ]] || { echo "Missing $SAMPLES_ALL"; exit 2; }
[[ -s "$SNAKEFILE"     ]] || { echo "Missing $SNAKEFILE"; exit 2; }
[[ -s "$D/config.ini"  ]] || { echo "Missing $D/config.ini"; exit 2; }
mkdir -p "$D/logs"
: > "$D/sequential_status.txt"

for SAMPLE in "${SAMPLES[@]}"; do
  if [[ -e "$D/output/$SAMPLE/results/.done" ]]; then
    echo "SKIP $SAMPLE already complete $(date -Is)" | tee -a "$D/sequential_status.txt"
    continue
  fi
  echo "START $SAMPLE $(date -Is)" | tee -a "$D/sequential_status.txt"

  # one row per run: BRAKER keys its work directory off the samples file
  { head -n 1 "$SAMPLES_ALL"; grep -E "^${SAMPLE}," "$SAMPLES_ALL"; } > "$D/samples.csv"
  [[ $(grep -c "^${SAMPLE}," "$D/samples.csv") -eq 1 ]] || {
    echo "FAILED $SAMPLE: expected exactly one sample row" | tee -a "$D/sequential_status.txt"; exit 3; }

  if [[ -n "${PROTEIN_DB:-}" ]] && ! grep -qF "$PROTEIN_DB" "$D/samples.csv"; then
    echo "FAILED $SAMPLE: samples.csv does not point at $PROTEIN_DB" | tee -a "$D/sequential_status.txt"; exit 5
  fi
  if ! grep -qF "$D/samples.csv" "$D/config.ini"; then
    echo "FAILED $SAMPLE: config.ini samples_file is not $D/samples.csv" | tee -a "$D/sequential_status.txt"; exit 6
  fi

  snakemake --snakefile "$SNAKEFILE" --cores "$CORES" \
    --use-apptainer --apptainer-prefix .apptainer_cache \
    --apptainer-args "$APPTAINER_ARGS" \
    --latency-wait 120 --restart-times 1 --rerun-incomplete \
    > "$D/logs/${SAMPLE}.workflow.log" 2>&1
  STATUS=$?
  if [[ $STATUS -ne 0 ]]; then
    echo "FAILED $SAMPLE exit=$STATUS $(date -Is)" | tee -a "$D/sequential_status.txt"
    exit "$STATUS"
  fi
  [[ -e "$D/output/$SAMPLE/results/.done" ]] || {
    echo "FAILED $SAMPLE: missing results/.done" | tee -a "$D/sequential_status.txt"; exit 4; }
  echo "DONE $SAMPLE $(date -Is)" | tee -a "$D/sequential_status.txt"
done
