#!/usr/bin/env bash
# Align the protein sequences of one FASTA file with a learned encoder.
# Usage: run.sh <in.fasta> <out.afa> <threads>
# SUPALIGN_MODEL names the packed encoder file (.sesp): the teacher (ESM-2
# 650M with the trained head) or the distilled student (ESM-2 35M).
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
exec "$here/target/release/supalign" "$1" "$2" --threads "$3" \
    --model "${SUPALIGN_MODEL:?set SUPALIGN_MODEL to a packed encoder file}"
