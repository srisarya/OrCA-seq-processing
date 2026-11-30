#!/usr/bin/env bash
set -euo pipefail
# x86-64-v3 is x86-only; on arm64 (Apple Silicon) leave the default target
if [[ "$(uname -m)" == "x86_64" ]]; then
    export RUSTFLAGS="-C target-cpu=x86-64-v3"
else
    unset RUSTFLAGS
fi
cargo install --locked --force --root "$CONDA_PREFIX" \
    --git https://github.com/rickbeeloo/barbell.git --rev 671cab1a barbell
