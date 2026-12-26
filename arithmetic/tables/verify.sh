#!/bin/sh
# Run in a temporary folder so an older compiled file cannot supply the result.
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp ../PrimeABC.lean Even.lean General.lean Family.lean calendar/Calendar.lean Compression.lean Limit.lean Optimal.lean Examples.lean count.py tables.py "$tmp/"
cd "$tmp"
export LEAN_PATH=.
# SHA-256 of the public source file at f3acbc1cf542d129ca29aa76ad334d65a589c2e8.
python3 -IB -S - <<'PY'
import hashlib,pathlib
for path in sorted(pathlib.Path(".").glob("*.lean")):
    print(hashlib.sha256(path.read_bytes()).hexdigest(),path.name)
assert hashlib.sha256(pathlib.Path("PrimeABC.lean").read_bytes()).hexdigest()=="9c640549483b9d7ad0b9baa43990654b163c44a5f4060eeb30744947b15d96a7"
PY
version="+leanprover/lean4:v4.37.0"
lean "$version" --version
lean "$version" -o PrimeABC.olean PrimeABC.lean >proof.log
lean "$version" Even.lean >>proof.log
lean "$version" Examples.lean >>proof.log
lean "$version" -o Compression.olean Compression.lean >>proof.log
lean "$version" -o Limit.olean Limit.lean >>proof.log
lean "$version" Optimal.lean >>proof.log
lean "$version" -o General.olean General.lean >>proof.log
lean "$version" Family.lean >>proof.log
lean "$version" Calendar.lean >>proof.log
python3 -IB -S - <<'PY'
from pathlib import Path
import re
seen=set()
for line in Path("proof.log").read_text().splitlines():
    r=re.fullmatch(r"'([\w.]+)' depends on axioms: \[([^\]]+)\]",line)
    assert r and set(r[2].split(", ")) <= {"propext","Classical.choice","Quot.sound"},line
    seen.add(r[1])
print("PASS",len(seen),"declarations with checked axiom lists")
for name in "reachParity evenMissing only49 allDepths counts49 orderABC completeABC reach_iff threeMoves impossiblePair fullPositions noHundred sevenfold thirdTestRedundant saturated allPositions jointSize minimumRows attained savings343 Power.rows Power.joinReads Power.minimumRows Power.attained Power.split_attained Power.saving Power.minimum_interior Power.minimum_boundary Power.allPositions Power.saturated Power.dichotomy Power.factor_p Power.topProper Power.twoSuffice Power.familyLower Power.familyAttained".split():
    assert "ABC168."+name in seen
    print("PASS ABC168."+name)
for name in "digit shared exact16_100 exact16_25 minima attained".split():
    assert "Calendar."+name in seen
    print("PASS Calendar."+name)
PY
cat proof.log
python3 -IB -S count.py
python3 -IB -S tables.py
