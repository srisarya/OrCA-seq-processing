#!/usr/bin/env bash
set -euo pipefail
# usage: install_barbell.sh <crates-version | git:<rev>> [prefix]
# e.g., bash scripts/auxiliary_code/install_barbell.sh git:671cab1a barbell_git_671cab1a
SPEC="${1:?version, e.g. 0.4.0 or git:671cab1a}"
PREFIX="${2:-$HOME/barbell_${SPEC//[:\/]/_}}"
export RUSTFLAGS="-C target-cpu=native"
if [[ "$SPEC" == git:* ]]; then
    cargo install --locked --root "$PREFIX" --git https://github.com/rickbeeloo/barbell.git --rev "${SPEC#git:}" barbell
else
    cargo install --locked --root "$PREFIX" barbell --version "$SPEC"
fi