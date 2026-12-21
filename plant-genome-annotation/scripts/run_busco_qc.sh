#!/usr/bin/env bash
# Protein BUSCO QC executed on local /tmp to avoid NFS metadata/file-not-found races
set -uo pipefail

PROTEIN=""
LINEAGE=""
BUSCO_DB=""
OUT_DIR=""
THREADS=32
BUSCO_BIN="busco"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --protein) PROTEIN="$2"; shift 2 ;;
    --lineage) LINEAGE="$2"; shift 2 ;;
    --busco-db) BUSCO_DB="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --busco-bin) BUSCO_BIN="$2"; shift 2 ;;
    *) echo "Unknown arg: $1" >&2; exit 1 ;;
  esac
done

if [[ -z "$PROTEIN" || -z "$LINEAGE" || -z "$BUSCO_DB" || -z "$OUT_DIR" ]]; then
  echo "Usage: $0 --protein FILE.fa --lineage LINEAGE --busco-db DIR --out-dir DIR [--threads 32]" >&2
  exit 1
fi

export PYTHONNOUSERSITE=1
BASE="$(basename "$PROTEIN" .fa)"
RUN_NAME="${BASE}_${LINEAGE}"
TMP="/tmp/busco_${BASE}_$$"
mkdir -p "$TMP" "$OUT_DIR"
cd "$TMP"

"$BUSCO_BIN" -i "$(readlink -f "$PROTEIN")" -m proteins -l "$LINEAGE" \
  -o "$RUN_NAME" --offline --download_path "$BUSCO_DB" \
  -c "$THREADS" --force > "$OUT_DIR/busco_${BASE}.log" 2>&1
RC=$?

cp -r "$TMP/$RUN_NAME"/short_summary* "$OUT_DIR/" 2>/dev/null || true
cp "$TMP/$RUN_NAME/run_$LINEAGE/full_table.tsv" "$OUT_DIR/HC_full_table.tsv" 2>/dev/null || true
rm -rf "$TMP"

echo "BUSCO_RC=$RC" >> "$OUT_DIR/busco_${BASE}.log"
grep -E "C:|Complete|Fragmented|Missing|Total" "$OUT_DIR"/short_summary*.txt 2>/dev/null || true
exit "$RC"
