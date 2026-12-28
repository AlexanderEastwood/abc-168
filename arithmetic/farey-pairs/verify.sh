#!/bin/sh
# Requires a prepared Mathlib environment matching the companion proof.
set -eu
cd "$(dirname "$0")"
here="$PWD"
export FAREY_BASE="${FAREY_BASE:-$here/../farey-blocks}"
cd "${MATHLIB_PROJECT:-$FAREY_BASE/proof}"
export LEAN_PATH="$(lake env printenv LEAN_PATH)"
export LEAN_BIN="$(lake env which lean)"
python3 -IB -S "$here/verify.py"
