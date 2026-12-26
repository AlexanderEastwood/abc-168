#!/bin/sh
# Run here after preparing pinned Mathlib. A cache may also be supplied externally.
set -eu
cd "$(dirname "$0")"
src="$PWD"
project=${MATHLIB_PROJECT:-"$src"}
d=$(mktemp -d "${TMPDIR:-/tmp}/radon-replay.XXXXXXXX")
trap 'rm -rf "$d"' EXIT
sources="Types Fiber GramDigits GramFibers Gram Averages Layers Projectors Counts Closed Normalize Images Original General Relations RelationsNorm Readout Fixed Restore Keep Recursive KeepCount Transport Main"
for unit in $sources; do cp "$unit.lean" "$d/"; done
cp lean-toolchain "$d/"
cd "$project"
mathlib_path=$(lake env printenv LEAN_PATH)
lean_bin=$(lake env which lean)
cd "$d"
export LEAN_PATH="$d:$mathlib_path"
"$lean_bin" --version | grep -F 'version 4.35.0,'
for unit in $sources; do
    "$lean_bin" -DwarningAsError=true -o "$unit.olean" "$unit.lean" >> audit.log || { cat audit.log; exit 1; }
done
cat audit.log
python3 -IB -S - <<'PY'
from pathlib import Path
import re, hashlib
seen=set()
files=sorted(Path().glob("*.lean"))
for f in files:
    print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name)
for line in Path("audit.log").read_text().splitlines():
    if "depends on axioms" in line:
        m=re.fullmatch(r"'([\w.]+)' depends on axioms: \[([^\]]+)\]",line)
        assert m and set(m[2].split(", ")) <= {"propext","Classical.choice","Quot.sound"},line
        seen.add(m[1])
required="""gram_rank energy_rank original_range original_count distinct_binary nullity real_minimum binary_minimum all_dependencies all_real_dependencies canonical_readout least_norm fixes_scores generate integer_span retained_span count_retained retained_independent closed_nullity zero_cases cap_on_savings example343 unique_key index_spec selected original_nullity original_cap savings_eq original_formula gram_entry restore restore_one same_chart mixed_chart target_closed no_savings saving_cap"""
for label in required.split():
    assert "PPR."+label in seen,label
print("Lean PASS,",len(files),"modules,",len(seen),"audited declarations with standard axioms only")
PY
cd "$src"
for test in stress whole decoder; do
    python3 -IB -S "$test.py" >"$d/$test.txt"
    diff -u "$test.txt" "$d/$test.txt"
    echo "$test.py reproduced $test.txt"
done
