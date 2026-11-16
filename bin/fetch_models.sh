#!/usr/bin/env bash
# Download supalign model files from the alpha download site and verify them.
# Usage: fetch_models.sh [student|head|teacher|all] [DIRECTORY]
#   student  student-esm35.sesp and its settings file (127 MiB), CPU mode
#   head     teacher-head-v2.tar.gz (2.6 MiB), teacher with the GPU server
#   teacher  teacher-esm650.sesp (2.4 GiB), teacher on CPU inside the binary
# The site asks for the password of user "alpha". The script prompts for it,
# or reads it from the file named in SUPALIGN_PASSWORD_FILE. Broken downloads
# resume on the next call.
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
if [[ -n "${SUPALIGN_PASSWORD_FILE:-}" ]]; then
    password="$(head -n 1 "$SUPALIGN_PASSWORD_FILE")"
else
    read -r -s -p "Password for user alpha: " password; echo
fi
mkdir -p "$dir"
cd "$dir"
fetch() {  # NAME [extra curl options]: the login goes through standard input, not the command line
    local name="$1"; shift
    printf 'user = "alpha:%s"\n' "$password" |
        curl --config - --fail --location --silent --show-error "$@" -o "$name" "$base/$name"
}
fetch SHA256SUMS
for name in "${files[@]}"; do
    echo "downloading $name"
    fetch "$name" --continue-at -
done
sha256sum --check --ignore-missing SHA256SUMS
