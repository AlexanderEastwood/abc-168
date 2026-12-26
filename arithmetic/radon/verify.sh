#!/bin/sh
# Start in this directory with a prepared Mathlib cache.
# MATHLIB_PROJECT can point at an existing project with the same Mathlib revision.
set -eu
cd "$(dirname "$0")"
src="$PWD"
project=${MATHLIB_PROJECT:-"$src"}
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
sources="Spatial Kernels Scaling Isolate Retained Fold Rank Distinct Binary Main"
for unit in $sources; do cp "$unit.lean" "$d/"; done
cp lean-toolchain "$d/"
cd "$project"
mathlib_path=$(lake env printenv LEAN_PATH)
lean_bin=$(lake env which lean)
cd "$d"
export LEAN_PATH="$d:$mathlib_path"
"$lean_bin" --version | grep -F 'version 4.35.0,'
for unit in $sources; do
    "$lean_bin" -o "$unit.olean" "$unit.lean" >> audit.log || { cat audit.log; exit 1; }
done
cat audit.log
python3 -IB -S - <<'PY'
from pathlib import Path
import re, hashlib
seen=set()
for f in sorted(Path().glob("*.lean")):
    print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name)
for line in Path("audit.log").read_text().splitlines():
    if "depends on axioms" in line:
        m=re.fullmatch(r"'([\w.]+)' depends on axioms: \[([^\]]+)\]",line)
        assert m and set(m[2].split(", ")) <= {"propext","Classical.choice","Quot.sound"},line
        seen.add(m[1])
for label in ("restore","independent","different_count","exact_rank","exact_nullity",
              "real_minimum","binary_minimum","range_eq_original","range_eq_queries",
              "card_queries"):
    assert "Radon343."+label in seen,label
assert {"Spatial.isolate343","Spatial.isolate49"} <= seen
print("Passed",len(seen),"declarations with standard axioms only")
PY
cd "$src"
python3 -IB -S indexing.py
python3 -IB -S check.py
