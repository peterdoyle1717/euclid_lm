#!/bin/bash
# run_doob_vrange.sh — chunked v-range sweep on doob using euclid_oneshot.
#
# Usage:
#   scripts/run_doob_vrange.sh VMIN VMAX OUTDIR [WORKERS]
#
# Example:
#   scripts/run_doob_vrange.sh 4 50 /tmp/oneshot_4_50          # 96 workers default
#   scripts/run_doob_vrange.sh 31 50 /tmp/oneshot_31_50 64
#
# Behaviour:
#   - builds CLERS list from ~/neo/data/objs/v$v/  (one CLERS per OBJ filename)
#   - splits into N chunks (N=workers, default 96)
#   - one chunk worker per OS process (no per-net subprocess)
#   - GNU parallel, nice 19, OPENBLAS_NUM_THREADS=1
#   - durable run dir: OUTDIR/{chunks,parts,fail_objs,run.stderr,run.stdout,
#     commands.txt,manifest.txt,clers_all.txt,summary.txt}
#   - failed OBJs land in OUTDIR/fail_objs/v<V>_<CLERS>.obj
#   - no .bends files anywhere
#
# Caller is expected to be on doob (or any host that has ~/neo/data/objs/ and
# this euclid_lm tree built — `make` in the repo root).
#
set -euo pipefail

if [ "$#" -lt 3 ]; then
    echo "usage: $0 VMIN VMAX OUTDIR [WORKERS]" >&2
    exit 2
fi

VMIN=$1
VMAX=$2
OUTDIR=$3
WORKERS=${4:-96}

if [ "$VMIN" -lt 4 ] || [ "$VMAX" -gt 200 ] || [ "$VMIN" -gt "$VMAX" ]; then
    echo "VMIN/VMAX out of range" >&2
    exit 2
fi

OBJS_ROOT="${OBJS_ROOT:-$HOME/neo/data/objs}"
TOOL_DIR="$(cd "$(dirname "$0")/.." && pwd)"
BIN="$TOOL_DIR/bin/euclid_oneshot"

if [ ! -x "$BIN" ]; then
    echo "binary not found at $BIN; run 'make' first" >&2
    exit 1
fi

# fresh outdir; refuse to clobber a pre-existing one with content
if [ -e "$OUTDIR" ]; then
    if [ -n "$(ls -A "$OUTDIR" 2>/dev/null || true)" ]; then
        echo "$OUTDIR exists and is non-empty; refusing to clobber" >&2
        exit 1
    fi
fi
mkdir -p "$OUTDIR/chunks"

CLERS_LIST="$OUTDIR/clers_all.txt"
echo "[$(date -Is)] building CLERS list for v=$VMIN..$VMAX" >&2
: > "$CLERS_LIST"
for v in $(seq "$VMIN" "$VMAX"); do
    if [ -d "$OBJS_ROOT/v$v" ]; then
        ls "$OBJS_ROOT/v$v" 2>/dev/null | sed "s/\.obj$//" >> "$CLERS_LIST"
    fi
done
N_CASES=$(wc -l < "$CLERS_LIST")
echo "[$(date -Is)] $N_CASES CLERS" >&2

if [ "$N_CASES" -eq 0 ]; then
    echo "no CLERS found under $OBJS_ROOT/v{$VMIN..$VMAX}/" >&2
    exit 1
fi

cd "$OUTDIR/chunks"
split -n "l/$WORKERS" -d --suffix-length=3 "$CLERS_LIST" chunk_
N_CHUNKS=$(ls "$OUTDIR/chunks" | wc -l)

# manifest + commands.txt for provenance
{
    echo "vmin=$VMIN"
    echo "vmax=$VMAX"
    echo "n_cases=$N_CASES"
    echo "n_chunks=$N_CHUNKS"
    echo "workers=$WORKERS"
    echo "objs_root=$OBJS_ROOT"
    echo "tool_dir=$TOOL_DIR"
    echo "binary=$BIN"
    echo "binary_md5=$(md5sum "$BIN" 2>/dev/null | awk '{print $1}')"
    echo "host=$(hostname)"
    echo "started_iso=$(date -Is)"
    echo "git_rev=$(git -C "$TOOL_DIR/../.." rev-parse HEAD 2>/dev/null || echo unknown)"
} > "$OUTDIR/manifest.txt"

cat > "$OUTDIR/commands.txt" <<EOF
# To reproduce:
export OPENBLAS_NUM_THREADS=1
parallel --nice 19 -j $WORKERS --env OPENBLAS_NUM_THREADS \\
  '$BIN --input-list {} --out-dir $OUTDIR' \\
  ::: $OUTDIR/chunks/chunk_*
EOF

echo "[$(date -Is)] launching $N_CHUNKS chunks on $WORKERS workers (nice 19)" >&2
export OPENBLAS_NUM_THREADS=1
/usr/bin/time -v parallel --nice 19 -j "$WORKERS" --env OPENBLAS_NUM_THREADS \
    "$BIN --input-list {} --out-dir $OUTDIR" \
    ::: "$OUTDIR"/chunks/chunk_* \
    > "$OUTDIR/run.stdout" 2> "$OUTDIR/run.stderr"
RC=$?

echo "[$(date -Is)] sweep exit=$RC" >&2

# concatenated TSV (header from any one part + data from all)
RESULTS_TSV="$OUTDIR/results.tsv"
if ls "$OUTDIR/parts/"*.tsv >/dev/null 2>&1; then
    head -1 "$(ls "$OUTDIR"/parts/*.tsv | head -1)" > "$RESULTS_TSV"
    awk -F"\t" 'FNR>1' "$OUTDIR"/parts/*.tsv >> "$RESULTS_TSV"
fi

# summary
ACCEPT=$(awk -F"\t" 'FNR>1 && $5=="ACCEPT"' "$OUTDIR"/parts/*.tsv | wc -l)
REJECT=$(awk -F"\t" 'FNR>1 && $5=="REJECT"' "$OUTDIR"/parts/*.tsv | wc -l)
TOTAL=$(awk -F"\t" 'FNR>1' "$OUTDIR"/parts/*.tsv | wc -l)
NFAIL=$(ls "$OUTDIR/fail_objs" 2>/dev/null | wc -l)
NBENDS=$(find "$OUTDIR" -name '*.bends' 2>/dev/null | wc -l)

{
    echo "finished_iso=$(date -Is)"
    grep -E 'Elapsed|User time|System time|Maximum|Exit status' "$OUTDIR/run.stderr"
    echo "total_rows=$TOTAL"
    echo "accept=$ACCEPT"
    echo "reject=$REJECT"
    echo "fail_obj_count=$NFAIL"
    echo "bends_files_written=$NBENDS"
    echo "exit_code=$RC"
} > "$OUTDIR/summary.txt"

cat "$OUTDIR/summary.txt"
echo
echo "results in $OUTDIR"
exit "$RC"
