#!/usr/bin/env bash
# Print HTTP status codes of the download site without and with the login.
# The password comes from the private file written by set-password.sh.
# Usage: hosting/verify-login.sh [BASE_URL]
set -euo pipefail
base="${1:-https://supalign.newlineages.com}"
password_file="$HOME/.secrets/supalign-download-password.txt"
for path in / /SHA256SUMS /student-esm35.sesp.params /teacher-esm650.sesp; do
    anon=$(curl -s -o /dev/null -w '%{http_code}' --max-time 20 --head "$base$path")
    wrong=$(printf 'user = "alpha:%s"\n' "not-the-password" |
        curl -s -o /dev/null -w '%{http_code}' --max-time 20 --head --config - "$base$path")
    auth=$(printf 'user = "alpha:%s"\n' "$(cat "$password_file")" |
        curl -s -o /dev/null -w '%{http_code}' --max-time 20 --head --config - "$base$path")
    echo "$path  anonymous=$anon  wrong-password=$wrong  with-login=$auth"
done
