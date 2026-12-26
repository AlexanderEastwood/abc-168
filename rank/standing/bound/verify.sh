#!/bin/sh
set -eu
cd "$(dirname "$0")"
: "${MATHLIB_PROJECT:?Set MATHLIB_PROJECT to the absolute path of a project with mathlib v4.35.0 built}"
: "${PYTHON:=python3}"
case "$MATHLIB_PROJECT" in
  /*) ;;
  *) echo "MATHLIB_PROJECT must be an absolute path" >&2; exit 1 ;;
esac
lib="$MATHLIB_PROJECT/.lake/packages/mathlib"
test -d "$lib/.lake/build/lib/lean/Mathlib" || { echo "Missing mathlib build in $lib" >&2; exit 1; }
if test -e "$lib/.git"; then
    rev=$(git -C "$lib" rev-parse HEAD)
    test "$rev" = 56a005855ea17e0b0958f73ec801ae140b0a1679 || {
        echo "Unexpected mathlib revision $rev" >&2
        exit 1
    }
else
    echo "Warning: mathlib has no Git metadata. Revision could not be checked." >&2
fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp WaveBound.lean lean-toolchain check-lean.sh "$tmp/"
sh "$tmp/check-lean.sh" > "$tmp/lean.txt"
diff -u lean.txt "$tmp/lean.txt"
test "$(grep -Ec "^'WaveBound[.][[:alnum:]_]*' depends on axioms: \[propext, Classical.choice, Quot.sound\]$" "$tmp/lean.txt")" -eq 15
echo "Lean source passed. All 15 axiom reports match."
for name in endpoints offshell; do
    "$PYTHON" -IB "$name.py" > "$tmp/$name.txt"
    diff -u "$name.txt" "$tmp/$name.txt"
    echo "$name passed."
done
"$PYTHON" -IB ../check.py > "$tmp/checks.txt"
diff -u ../checks.txt "$tmp/checks.txt"
echo "All five original standing-wave checks match."
