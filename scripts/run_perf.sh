#!/usr/bin/env bash
set -euo pipefail

OPENBLAS_PREFIX="${OPENBLAS_PREFIX:-$HOME/openblas}"
OPENBLAS_LIB="${OPENBLAS_LIB:-$OPENBLAS_PREFIX/lib}"
BUILD_DIR="${BUILD_DIR:-build}"
N="${N:-1200}"
K="${K:-1200}"
RUNS="${RUNS:-10}"
THREADS="${THREADS:-1 2 4 8 16}"

mkdir -p "$BUILD_DIR"
OUT="$BUILD_DIR/performance_results.csv"
echo "type,threads,run,n,k,my_time,openblas_time,relative_percent" > "$OUT"

for type in float double; do
  for th in $THREADS; do
    echo "===== type=$type threads=$th n=$N k=$K runs=$RUNS ====="
    export OPENBLAS_NUM_THREADS="$th"
    export LD_LIBRARY_PATH="$OPENBLAS_LIB:${LD_LIBRARY_PATH:-}"
    "$BUILD_DIR/perf_syrk" --type "$type" --n "$N" --k "$K" --runs "$RUNS" | tee "$BUILD_DIR/perf_${type}_${th}.txt"
    awk -v type="$type" -v th="$th" '
      /^run=/ {
        run=""; n=""; k=""; mt=""; ot=""; rp="";
        for (i=1; i<=NF; i++) {
          split($i, a, "=");
          if (a[1] == "run") run=a[2];
          if (a[1] == "n") n=a[2];
          if (a[1] == "k") k=a[2];
          if (a[1] == "my_time") mt=a[2];
          if (a[1] == "openblas_time") ot=a[2];
          if (a[1] == "relative_percent") rp=a[2];
        }
        print type "," th "," run "," n "," k "," mt "," ot "," rp;
      }
    ' "$BUILD_DIR/perf_${type}_${th}.txt" >> "$OUT"
  done
done

echo "Performance CSV saved to $OUT"
