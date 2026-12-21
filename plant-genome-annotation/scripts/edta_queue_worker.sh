#!/usr/bin/env bash
# Multi-server load-aware EDTA-mod queue worker (atomic mkdir locks on shared NFS)
set -uo pipefail

QUEUE_DIR=""
CFG_TMPL=""
ZGTOOLS="zgtools"
HOST_TAG="$(hostname -s)"
MAX_JOBS=2
MAX_LOAD=80
THREADS=24
PARALLEL_SUBTASKS=2
POLL_INTERVAL=60

while [[ $# -gt 0 ]]; do
  case "$1" in
    --queue-dir) QUEUE_DIR="$2"; shift 2 ;;
    --cfg-tmpl) CFG_TMPL="$2"; shift 2 ;;
    --zgtools) ZGTOOLS="$2"; shift 2 ;;
    --host-tag) HOST_TAG="$2"; shift 2 ;;
    --max-jobs) MAX_JOBS="$2"; shift 2 ;;
    --max-load) MAX_LOAD="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --parallel-subtasks) PARALLEL_SUBTASKS="$2"; shift 2 ;;
    --poll-interval) POLL_INTERVAL="$2"; shift 2 ;;
    *) echo "Unknown arg: $1" >&2; exit 1 ;;
  esac
done

if [[ -z "$QUEUE_DIR" || -z "$CFG_TMPL" ]]; then
  echo "Usage: $0 --queue-dir DIR --cfg-tmpl Run_EDTA.cfg [--zgtools PATH] [--host-tag TAG] [--max-jobs N] [--max-load N] [--threads N]" >&2
  exit 1
fi

mkdir -p "$QUEUE_DIR/locks" "$QUEUE_DIR/logs"
echo "[$(date '+%F %T')] WORKER START host=$HOST_TAG max_jobs=$MAX_JOBS max_load=$MAX_LOAD threads=${THREADS}x${PARALLEL_SUBTASKS}"

while true; do
  REMAINING=0
  while IFS=$'\t' read -r NAME GRP FA OUTDIR; do
    [[ -z "$NAME" || "$NAME" == \#* ]] && continue
    if [[ ! -d "$QUEUE_DIR/locks/$NAME.lock" && ! -f "$QUEUE_DIR/locks/$NAME.done" ]]; then
      REMAINING=$((REMAINING + 1))
    fi
  done < "$QUEUE_DIR/queue.tsv"

  if [[ "$REMAINING" -eq 0 ]]; then
    echo "[$(date '+%F %T')] ALL QUEUE ITEMS CLAIMED on $HOST_TAG; exiting worker."
    break
  fi

  RUNNING=$(pgrep -u "$USER" -f "zg-EDTA-mod Run_EDTA.cfg" 2>/dev/null | wc -l)
  LOAD=$(awk '{printf "%d", $1}' /proc/loadavg)

  if [[ "$RUNNING" -lt "$MAX_JOBS" && "$LOAD" -lt "$MAX_LOAD" ]]; then
    CLAIMED=""
    while IFS=$'\t' read -r NAME GRP FA OUTDIR; do
      [[ -z "$NAME" || "$NAME" == \#* ]] && continue
      [[ -f "$QUEUE_DIR/locks/$NAME.done" ]] && continue
      if mkdir "$QUEUE_DIR/locks/$NAME.lock" 2>/dev/null; then
        echo "$HOST_TAG $(date '+%F %T')" > "$QUEUE_DIR/locks/$NAME.lock/owner"
        CLAIMED="$NAME"
        echo "[$(date '+%F %T')] CLAIMED $NAME ($GRP) on $HOST_TAG (running=$RUNNING load=$LOAD)"
        mkdir -p "$OUTDIR"
        ln -sf "$(readlink -f "$FA")" "$OUTDIR/genome.fa"
        sed -e "s/^EDTA_subtask_threads=.*/EDTA_subtask_threads=$THREADS/" \
            -e "s/^EDTA_parallel_subtask_num=.*/EDTA_parallel_subtask_num=$PARALLEL_SUBTASKS/" \
            -e "s/^TEtrimmer_threads=.*/TEtrimmer_threads=$THREADS/" \
            -e "s/^RepeatMasker_threads=.*/RepeatMasker_threads=$THREADS/" \
            -e "s/^RepeatMasker_parallel_num=.*/RepeatMasker_parallel_num=$PARALLEL_SUBTASKS/" \
            "$CFG_TMPL" > "$OUTDIR/Run_EDTA.cfg"
        (
          cd "$OUTDIR"
          "$ZGTOOLS" EDTA-mod Run_EDTA.cfg > edta_mod.log 2>&1
          RC=$?
          echo "host=$HOST_TAG rc=$RC end=$(date '+%F %T')" > "$QUEUE_DIR/locks/$NAME.done"
          echo "[$(date '+%F %T')] FINISHED $NAME on $HOST_TAG rc=$RC"
        ) < /dev/null &
        sleep 10
        break
      fi
    done < "$QUEUE_DIR/queue.tsv"
    [[ -n "$CLAIMED" ]] && continue
  fi
  sleep "$POLL_INTERVAL"
done
