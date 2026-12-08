#!/usr/bin/env bash
set -euo pipefail
<<<<<<< HEAD
# x86-64-v3 is x86-only; on arm64 (Apple Silicon) leave the default target
if [[ "$(uname -m)" == "x86_64" ]]; then
    export RUSTFLAGS="-C target-cpu=x86-64-v3"
else
    unset RUSTFLAGS
fi
=======
# Portable build: RUSTFLAGS from the environment overrides any target-cpu=native in ~/.cargo/config.toml
export RUSTFLAGS="-C target-cpu=x86-64-v3" CFLAGS="-march=x86-64-v3" CXXFLAGS="-march=x86-64-v3"
>>>>>>> 4bdf513 (set CFLAGS/CXXFLAGS to x86-64-v3 alongside RUSTFLAGS. to avoid SIGILL (exit 132) at startup caused by old default flags)
cargo install --locked --force --root "$CONDA_PREFIX" \
    --git https://github.com/rickbeeloo/barbell.git --rev 671cab1a barbell
