#!/bin/sh
# Run here after preparing pinned Mathlib. A cache may also be supplied externally.
set -eu
cd "$(dirname "$0")"
src="$PWD"
project=${MATHLIB_PROJECT:-"$src"}
d=$(mktemp -d "${TMPDIR:-/tmp}/walk-replay.XXXXXXXX")
trap 'rm -rf "$d"' EXIT
sources="Farey FareyTrace Fourth Spectrum Signed Row Criterion FareyCRT Block Scalar TensorCriterion Correction Consequences Digits Three Bounds TV Orbits Profile Two FourthTV ProductProfile Return Counts CountCRT Paired LocalSite Addition FactorInduction QuotientBridge Assembly UnitLift Reach Contraction Radius Convergence FourDef FourLaw FourLocal FourEvent FourCRT FourProjection FourProduct FourBounds FourNecessary PoissonLimit PoissonLimitExistence PoissonLimitTail PoissonNecessary FourCounter Transition"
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
required="""Farey24.unequal FareyMoment.Digits.endpoint_initial FareyMoment.Digits.marked_card FareyMoment.Digits.neighbour_iff FareyMoment.Digits.orientedCRT FareyMoment.Digits.prime_power_bound FareyMoment.Digits.prime_power_exact FareyMoment.Digits.prime_power_nonunit_count FareyMoment.Digits.primitiveCRT_val FareyMoment.Digits.primitive_card FareyMoment.Digits.probability_eq_walk FareyMoment.Digits.three_digits FareyMoment.Digits.three_unit_kernel FareyMoment.Digits.three_wordCRT FareyMoment.Digits.two_kernel FareyMoment.Digits.two_signed_support FareyMoment.Digits.unit_count FareyMoment.Digits.word_count FareyMoment.Walk.Fourth.local_bounds FareyMoment.Walk.Fourth.squeeze FareyMoment.Walk.abs_lt_one FareyMoment.Walk.coordinate FareyMoment.Walk.corrected_coordinate FareyMoment.Walk.corrected_euclidean FareyMoment.Walk.corrected_tolerance FareyMoment.Walk.euclidean FareyMoment.Walk.farey_euclidean_exact FareyMoment.Walk.farey_tv_four FareyMoment.Walk.geometric FareyMoment.Walk.geometric_all FareyMoment.Walk.geometric_tendsto FareyMoment.Walk.level15_word_error FareyMoment.Walk.level15_word_return FareyMoment.Walk.push_flat FareyMoment.Walk.rate_range FareyMoment.Walk.return_identity FareyMoment.Walk.three_lower FareyMoment.Walk.tv_bool FareyMoment.Walk.tv_mul FareyMoment.Walk.tv_orbits FareyMoment.Walk.tv_orbits_flat FareyMoment.Walk.tv_orbits_invariant FareyMoment.Walk.tv_orbits_le FareyMoment.Walk.tv_product FareyMoment.Walk.tv_push FareyMoment.Walk.tv_square FareyMoment.Walk.tv_tensor FareyMoment.Walk.word_bound FareyMoment.Walk.word_euclidean FareyMoment.Walk.word_tv_bound FareyMoment.Walk.word_tv_tendsto FareyMoment.adjacent_vertexCRT FareyMoment.block_charpoly FareyMoment.corrected_card FareyMoment.corrected_charpoly FareyMoment.corrected_roots FareyMoment.corrected_spectrum FareyMoment.diagonal_twenty_four FareyMoment.fourth_discrepancy FareyMoment.level12_holds FareyMoment.level15_bound_fails FareyMoment.level20_holds FareyMoment.level21_bound_fails FareyMoment.level24_fails FareyMoment.level36_fails FareyMoment.level45_fails FareyMoment.prescription_iff FareyMoment.printed_case24 FareyMoment.proposed_card FareyMoment.realA_symmetric FareyMoment.return_rate_fails FareyMoment.row_diag FareyMoment.row_formula FareyMoment.scalar_criterion FareyMoment.signed_criterion FareyMoment.spectrum_discrepancy FareyMoment.tensor_criterion FareyMoment.transitive FareyMoment.vertex_card_mul FareyProfile.all_models FareyProfile.any_start FareyProfile.beta_iff_minFac FareyProfile.digit_transition_iff FareyProfile.exists_digit_unit FareyProfile.factor_floor FareyProfile.fixed_three_counter FareyProfile.fixed_three_lower FareyProfile.fourCRT FareyProfile.four_count FareyProfile.four_eq FareyProfile.four_lower FareyProfile.four_projection FareyProfile.four_sharp FareyProfile.four_sum FareyProfile.four_unit FareyProfile.fourth_iff FareyProfile.fourth_ratio_limit FareyProfile.has_event FareyProfile.localCount_sum FareyProfile.local_event FareyProfile.odd_digit_three FareyProfile.odd_farey_four FareyProfile.odd_farey_four_error FareyProfile.odd_farey_three FareyProfile.odd_induction FareyProfile.pairedSite FareyProfile.paired_profile FareyProfile.phi_error FareyProfile.phi_overlap FareyProfile.phi_tendsto FareyProfile.poisson_comparison FareyProfile.prime_sum FareyProfile.product_profile FareyProfile.profile_eq_phi FareyProfile.project_iff FareyProfile.quotient_profile FareyProfile.realized FareyProfile.site FareyProfile.site_probability FareyProfile.three_limit FareyProfile.three_necessary FareyProfile.three_positive FareyProfile.three_positive_double FareyProfile.three_profile FareyProfile.transferred FareyProfile.transition FareyProfile.transition_four FareyProfile.transition_iff FareyProfile.transition_modulus FareyProfile.transition_sequence FareyProfile.two_profile FareyProfile.two_tv FareyProfile.witness_join FareyProfile.word_distance"""
for label in required.split():
    assert label in seen,label
print("Lean PASS,",len(files),"modules,",len(seen),"audited declarations with standard axioms only")
PY
cd "$src/../checks"
for name in mixing profiles fourth_check challenge_transition; do
    python3 -IB -S "$name.py" > "$d/$name.txt"
    diff -u "$name.txt" "$d/$name.txt"
    echo "Exact replay matched $name.txt"
done
