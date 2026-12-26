#!/bin/sh
# Run here after preparing pinned Mathlib. A cache may also be supplied externally.
set -eu
cd "$(dirname "$0")"
src="$PWD"
project=${MATHLIB_PROJECT:-"$src"}
d=$(mktemp -d "${TMPDIR:-/tmp}/radon-replay.XXXXXXXX")
trap 'rm -rf "$d"' EXIT
sources="ChartDefs PrimeFiber Chart Bank Images Orbit CRT Tensor TensorJoin Split Combine LocalDefs LocalCount LocalProject LocalChain LocalMean LocalTrace LocalGram LocalExpansion LocalRankBase LocalRank Product Arithmetic Main Example Farey FareyTrace Fourth FourthCheck Spectrum Distinct24"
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
required="""CR.exact_minimum CR.closed_rank CR.product_identity CR.prime_identity CR.local_signed CR.local_raw CR.local_center CR.local_zero CR.rank_balance CR.profile_mul CR.composite_minimum CR.minimum_all CR.zero_minimum CR.example24 Farey24.unequal FareyMoment.fourth_discrepancy FareyMoment.trace_prediction FareyMoment.trace_twenty_four FareyMoment.spectrum_discrepancy CR.distinct24 CR.binary_distinct24"""
for label in required.split():
    assert label in seen,label
print("Lean PASS,",len(files),"modules,",len(seen),"audited declarations with standard axioms only")
PY
cd "$src"
for test in fourth farey minimum composite; do
    python3 -IB -S "$test.py" >"$d/$test.txt"
    diff -u "$test.txt" "$d/$test.txt"
    echo "$test.py reproduced $test.txt"
done
python3 -IB -S decoder24.py --relations >"$d/decoder24.txt"
diff -u decoder24.txt "$d/decoder24.txt"
echo "decoder24.py reproduced decoder24.txt"
