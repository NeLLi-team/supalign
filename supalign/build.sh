#!/usr/bin/env bash
# Build the supalign binary (target/release/supalign) from the locked dependencies.
set -euo pipefail
cd "$(dirname "$0")"
cargo build --release --locked
