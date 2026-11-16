#!/usr/bin/env bash
# Set the password of the download site. Stores the password in a private file
# for the owner to pass on to testers, and its bcrypt hash for the origin.
# Usage: hosting/set-password.sh            prompt for a new password
#        hosting/set-password.sh --random   generate one without showing it
# Afterwards: systemctl --user restart supalign-origin.service
set -euo pipefail
caddy="$HOME/.local/lib/supalign/caddy-2.11.7/caddy"
env_file="$HOME/.secrets/supalign-auth.env"
password_file="$HOME/.secrets/supalign-download-password.txt"
umask 077
if [[ "${1:-}" == "--random" ]]; then
    password="$(openssl rand -base64 24 | tr -d '\n/+=' | cut -c1-24)"
else
    read -r -s -p "Password for user alpha: " password; echo
    read -r -s -p "Repeat: " again; echo
    [[ "$password" == "$again" ]] || { echo "passwords differ" >&2; exit 1; }
fi
[[ ${#password} -ge 12 ]] || { echo "password must have at least 12 characters" >&2; exit 1; }
# The hash command reads one line from standard input.
hash="$(printf '%s\n' "$password" | "$caddy" hash-password --algorithm bcrypt)"
[[ "$hash" == \$2* ]] || { echo "hashing failed" >&2; exit 1; }
printf '%s\n' "$password" > "$password_file"
printf 'SUPALIGN_AUTH_HASH=%s\n' "$hash" > "$env_file"
echo "wrote $password_file and $env_file"
