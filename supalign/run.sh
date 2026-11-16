#!/usr/bin/env bash
# Align the protein sequences of one FASTA file.
# Usage: run.sh <in.fasta> <out.afa> <threads>
# Without a model, residue pairs are scored with substitution matrices. Set
# SUPALIGN_MODEL to a packed encoder file (.sesp) to score them with that model.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
if [[ -n "${SUPALIGN_MODEL:-}" ]]; then
    exec "$here/target/release/supalign" "$1" "$2" --threads "$3" --model "$SUPALIGN_MODEL"
fi
exec "$here/target/release/supalign" "$1" "$2" --threads "$3"
