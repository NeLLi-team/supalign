#!/usr/bin/env bash
# Download the public supalign model files and verify them.
# Usage: fetch_models.sh [student|head|teacher|all] [DIRECTORY]
#   student  student-esm35.sesp and its settings file (127 MiB), CPU mode
#   head     teacher-head-v2.tar.gz (2.6 MiB), teacher with the GPU server
#   teacher  teacher-esm650.sesp (2.4 GiB), teacher on CPU inside the binary
# Broken downloads resume on the next call.
set -euo pipefail
base="${SUPALIGN_DOWNLOAD_URL:-https://supalign.newlineages.com}"
what="${1:-student}"
dir="${2:-models}"
case "$what" in
    student) files=(student-esm35.sesp student-esm35.sesp.params) ;;
    head) files=(teacher-head-v2.tar.gz) ;;
    teacher) files=(teacher-esm650.sesp) ;;
    all) files=(student-esm35.sesp student-esm35.sesp.params teacher-head-v2.tar.gz teacher-esm650.sesp) ;;
    *) echo "usage: fetch_models.sh [student|head|teacher|all] [DIRECTORY]" >&2; exit 2 ;;
esac
mkdir -p "$dir"
cd "$dir"
fetch() {  # NAME [extra curl options]
    local name="$1"; shift
    curl --fail --location --silent --show-error "$@" -o "$name" "$base/$name"
}
fetch SHA256SUMS
for name in "${files[@]}"; do
    echo "downloading $name"
    fetch "$name" --continue-at -
done
sha256sum --check --ignore-missing SHA256SUMS
