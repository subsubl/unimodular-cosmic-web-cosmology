#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export ELAN_HOME="${ELAN_HOME:-$HERE/.elan}"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-$HERE/.cache}"
export PATH="$ELAN_HOME/bin:$PATH"

cd "$HERE"

echo "=== 1. Checking Lean toolchain ==="
lean --version

echo "=== 2. Checking zero sorrys ==="
if grep -rn '\bsorry\b' LambdaCDM/ LambdaCDM.lean; then
  echo "ERROR: found 'sorry' in Lean files!"
  exit 1
fi
echo "OK: 0 sorrys"

echo "=== 3. Building library (lake build) ==="
lake build

echo "=== 4. Running axiom audit ==="
lake env lean LambdaCDM/AxiomAudit.lean
echo "OK: all proofs verified!"
