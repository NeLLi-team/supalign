#!/usr/bin/env bash
# Timed run of one tool on the whole cohort: one family at a time, 8 threads,
# pinned to 8 cores (default 8-15; never 24-31, which another benchmark uses).
#
# Usage: TIMING_DIR=/ram/disk bench/timed_run.sh LABEL 'COMMAND' [DATASETS]
#   COMMAND is a shell command with {in}, {out} and {threads}.
#
# Inputs are read from, and outputs written to, TIMING_DIR (a RAM disk that
# holds a copy of the cohort in TIMING_DIR/paper940), so that the slow scratch
# disk does not enter the wall times. Afterwards the outputs are copied to
# work/runs/LABEL/ and scored for the whole cohort, the dev split and the
# held-out test split.
set -euo pipefail
label="$1"; cmd="$2"; datasets="${3:-BAliBASE,HOMSTRAD,QuanTest2}"
root="$(cd "$(dirname "$0")/.." && pwd)"
py="$root/.pixi/envs/default/bin/python"
: "${TIMING_DIR:?set TIMING_DIR to a RAM-disk directory that holds paper940/}"
export SUPALIGN_COHORT="$TIMING_DIR/paper940" SUPALIGN_RUNS="$TIMING_DIR/runs"
# The runner's messages go to a file first: a failure of the runner must stop
# this script, and a pipe into grep would hide its exit status.
messages="$(mktemp)"
trap 'rm -f "$messages"' EXIT
"$py" "$root/bench/evalmsa.py" run --tool "$label" --cmd "$cmd" --threads 8 --jobs 1 \
    --cores "${CORES:-8-15}" --datasets "$datasets" --split all --rerun > "$messages" 2>&1
grep -E "families,|failed:" "$messages" || true
for split in all dev test; do
    echo "== $label, split $split"
    "$py" "$root/bench/evalmsa.py" score --tool "$label" --datasets "$datasets" --split "$split"
done
mkdir -p "$root/work/runs/$label"
cp -r "$TIMING_DIR/runs/$label/." "$root/work/runs/$label/"
