#!/bin/sh
# Run here after preparing pinned Mathlib. A cache may also be supplied externally.
set -eu
cd "$(dirname "$0")"
src="$PWD"
project=${MATHLIB_PROJECT:-"$src"}
d=$(mktemp -d "${TMPDIR:-/tmp}/farey-replay.XXXXXXXX")
trap 'rm -rf "$d"' EXIT
sources="Farey FareyTrace Fourth Spectrum Signed Row Criterion FareyCRT Block Scalar TensorCriterion Correction Consequences"
for unit in $sources; do cp "$unit.lean" "$d/"; done
cp lean-toolchain "$d/"
cd "$project"
mathlib_path=$(lake env printenv LEAN_PATH)
lean_bin=$(lake env which lean)
cd "$d"
export LEAN_PATH="$d:$mathlib_path"
"$lean_bin" --version | grep -F 'version 4.35.0,'
for unit in $sources; do
    "$lean_bin" -DwarningAsError=true -o "$unit.olean" "$unit.lean" >> audit.log 2>&1 || { cat audit.log; exit 1; }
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
required="""Farey24.unequal FareyMoment.adjacent_vertexCRT FareyMoment.block_charpoly FareyMoment.corrected_card FareyMoment.corrected_charpoly FareyMoment.corrected_roots FareyMoment.corrected_spectrum FareyMoment.diagonal_twenty_four FareyMoment.fourth_discrepancy FareyMoment.level12_holds FareyMoment.level15_bound_fails FareyMoment.level20_holds FareyMoment.level21_bound_fails FareyMoment.level36_fails FareyMoment.level24_fails FareyMoment.level45_fails FareyMoment.prescription_iff FareyMoment.printed_case24 FareyMoment.proposed_card FareyMoment.realA_symmetric FareyMoment.return_rate_fails FareyMoment.row_diag FareyMoment.row_formula FareyMoment.scalar_criterion FareyMoment.signed_criterion FareyMoment.spectrum_discrepancy FareyMoment.tensor_criterion FareyMoment.transitive FareyMoment.vertex_card_mul"""
for label in required.split():
    assert label in seen,label
print("Lean PASS,",len(files),"modules,",len(seen),"audited declarations with standard axioms only")
PY
cd "$src"
python3 -IB -S poly24.py --include-45 >"$d/poly24.txt"
diff -u poly24.txt "$d/poly24.txt"
echo "Exact checks at 24, 15 and 45 reproduced poly24.txt"
python3 -IB -S moments.py >"$d/moments.txt"
diff -u moments.txt "$d/moments.txt"
echo "Paired rows and 887 fourth-moment comparisons reproduced moments.txt"
