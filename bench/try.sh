#!/usr/bin/env bash
# Run supalign with extra arguments on the dev split and print one summary line.
# Usage: bench/try.sh LABEL [DATASETS] [-- extra supalign arguments]
#   {key} in the extra arguments is replaced by the family key (for --emb paths).
# Runs 5 families at a time with 4 threads each on cores 0-19 (never 24-31).
set -euo pipefail
label="$1"; shift
datasets="BAliBASE,HOMSTRAD"
if [[ $# -gt 0 && "$1" != "--" ]]; then datasets="$1"; shift; fi
[[ $# -gt 0 && "$1" == "--" ]] && shift
root="$(cd "$(dirname "$0")/.." && pwd)"
bin="$root/supalign/target/release/supalign"
extra="$*"
cmd="key=\$(basename \$(dirname \$(dirname {in}))); $bin {in} {out} --threads {threads} ${extra//\{key\}/\$key}"
py="$root/.pixi/envs/default/bin/python"
"$py" "$root/bench/evalmsa.py" run --tool "$label" --cmd "$cmd" --threads 4 --jobs "${TRY_JOBS:-5}" \
    --cores "${TRY_CORES:-0-19}" --datasets "$datasets" --split "${SPLIT:-dev}" --rerun 2>&1 | grep -E "failed" | grep -v " 0 failed" || true
"$py" "$root/bench/evalmsa.py" score --tool "$label" --datasets "$datasets" --split "${SPLIT:-dev}" \
    | awk -v label="$label" -F'\t' '
        $2=="BAliBASE"||$2=="HOMSTRAD"||$2=="QuanTest2" {out=out sprintf(" %s SP %.4f TC %.4f t %.0fs |", substr($2,1,4), $5, $6, $8); s+=$5+$6; n+=2}
        $2 ~ /^RV/ {rv=rv sprintf(" %s %.3f/%.3f", $2, $5, $6)}
        END {printf "%-28s J %.4f |%s%s\n", label, s/n, out, rv}'
