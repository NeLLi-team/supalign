#!/usr/bin/env bash
# Check anonymous access to each file on the supalign model download site.
set -euo pipefail
base="${1:-https://supalign.newlineages.com}"
for path in / /SHA256SUMS /student-esm35.sesp /student-esm35.sesp.params /teacher-head-v2.tar.gz /teacher-esm650.sesp; do
    status=$(curl -q --silent --show-error --head --max-time 20 --output /dev/null --write-out '%{http_code}' "$base$path")
    echo "$path $status"
    [[ "$status" == 200 ]] || exit 1
done
