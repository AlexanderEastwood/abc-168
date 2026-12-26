#!/bin/sh
set -eu
cd "$(dirname "$0")"
: "${MATHLIB_PROJECT:?Set MATHLIB_PROJECT to a prebuilt mathlib project with the Lean version specified by lean-toolchain}"
LEAN_PATH=""
for lib in "$MATHLIB_PROJECT"/.lake/packages/*/.lake/build/lib/lean; do
  LEAN_PATH="${LEAN_PATH:+$LEAN_PATH:}$lib"
done
export LEAN_PATH
exec lean WaveBound.lean
