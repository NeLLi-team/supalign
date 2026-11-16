#!/usr/bin/env bash
# Run supalign on a copy of the input whose records are in a fixed
# pseudo-random order (sorted by the SHA-1 of the header line). Scores must not
# depend on the input order; compare a run through this wrapper with a plain run.
# Usage: bench/shuffled_run.sh IN OUT THREADS [supalign arguments...]
#   SUPALIGN_BIN selects another binary than supalign/target/release/supalign.
set -euo pipefail
in="$1"; out="$2"; threads="$3"; shift 3
for argument in "$@"; do
    # A stored embedding file follows the original record order.
    if [[ "$argument" == "--emb" ]]; then
        echo "shuffled_run.sh: --emb cannot be used with a shuffled input" >&2
        exit 2
    fi
done
root="$(cd "$(dirname "$0")/.." && pwd)"
bin="${SUPALIGN_BIN:-$root/supalign/target/release/supalign}"
tmp="$out.shuffled.fasta"
trap 'rm -f "$tmp"' EXIT
python3 -I - "$in" "$tmp" <<'PY'
import hashlib
import sys

records, name, seq = [], None, []
with open(sys.argv[1], encoding="utf-8") as handle:
    for line in handle:
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(seq)))
            name, seq = line, []
        else:
            seq.append(line)
if name is not None:
    records.append((name, "".join(seq)))
records.sort(key=lambda record: hashlib.sha1(record[0].encode()).hexdigest())
with open(sys.argv[2], "w", encoding="utf-8") as handle:
    for name, seq in records:
        handle.write(f"{name}\n{seq}\n")
PY
"$bin" "$tmp" "$out" --threads "$threads" "$@"
