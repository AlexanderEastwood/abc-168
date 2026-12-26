import Transport

/-! # Exact compression of the periodic projection energy family -/
namespace PPR
variable {p r s : ℕ} [NeZero p]

theorem retained_independent (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s) :
    LinearIndependent ℝ (retained (p:=p) (r:=r) (s:=s)) := by
  rw [linearIndependent_iff_card_eq_finrank_span]
  change _ = Module.finrank ℝ (Submodule.span ℝ _)
  rw [retained_span hp ho hs, energy_rank hp ho hs, count_retained hp ho hs]

/-- Count distinct score functions for a fixed lag, before linear compression. -/
noncomputable def total (p r s : ℕ) [NeZero p] :=
  (Set.range (original (1 : (RingN p r s)ˣ))).ncard

/-- The dimension of all relations among the distinct score functions. -/
noncomputable def savings (p r s : ℕ) [NeZero p] :=
  Module.finrank ℝ (LinearMap.ker
    (Fintype.linearCombination ℝ (energy (p:=p) (r:=r) (s:=s))))

theorem closed_nullity (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s) :
    2 * savings p r s =
      p^r * (p^(s-1) - 1) * ((p-1)*(p^(s-1)-1) - 4) := by
  rw [savings,nullity hp ho hs,target_closed hp ho hs]

theorem savings_eq (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s) (c : (RingN p r s)ˣ) :
    savings p r s = originalNullity c := by
  rw [savings,nullity hp ho hs,original_nullity hp ho hs]

theorem original_formula (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s) (c : (RingN p r s)ˣ) :
    2 * originalNullity c = p^r * (p^(s-1)-1) * ((p-1)*(p^(s-1)-1)-4) := by
  rw [← savings_eq hp ho hs,closed_nullity hp ho hs]

theorem zero_cases (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s) :
    savings p r s = 0 ↔ s = 1 ∨ (p = 3 ∧ s = 2) := by
  rw [savings,nullity hp ho hs,← no_savings (r:=r) hp ho hs]
  have := target_le_full (r:=r) hp ho hs
  omega
theorem cap_on_savings (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s) :
    (p+1) * savings p r s < total p r s := by
  rw [savings,total,nullity hp ho hs,original_count hp ho hs]
  exact saving_cap hp ho hs

theorem example343 : total 7 1 2 = 8232 ∧ target 7 1 2 = 7560 ∧ savings 7 1 2 = 672 := by
  have hp : Nat.Prime 7 := by decide
  have ho : 2 < 7 := by decide
  have hs : 1 ≤ 2 := by decide
  rw [total,original_count hp ho hs,savings,nullity hp ho hs]
  decide

#print PPR.RingN
#print PPR.Grid
#print PPR.hit
#print PPR.Image
#print PPR.originalNullity
#print PPR.Primitive
#print PPR.line
#print PPR.raw
#print PPR.original
#print PPR.FeatureFit
#print PPR.Binary
#print PPR.onBinary
#print PPR.directions
#print PPR.lags
#print PPR.target
#print PPR.keep
#print PPR.total
#print PPR.savings
#check unique_key
#check selected
#check savings_eq
#check original_cap
#check original_formula
#check original_count
#check real_minimum
#check binary_minimum
#check integer_span
#check retained_independent
#check closed_nullity
#check zero_cases
#check cap_on_savings
#check all_real_dependencies
#check least_norm
#check example343
#print axioms gram_rank
#print axioms energy_rank
#print axioms original_range
#print axioms original_count
#print axioms distinct_binary
#print axioms nullity
#print axioms real_minimum
#print axioms binary_minimum
#print axioms all_dependencies
#print axioms all_real_dependencies
#print axioms canonical_readout
#print axioms least_norm
#print axioms fixes_scores
#print axioms generate
#print axioms integer_span
#print axioms retained_span
#print axioms count_retained
#print axioms retained_independent
#print axioms closed_nullity
#print axioms zero_cases
#print axioms cap_on_savings
#print axioms example343
#print axioms unique_key
#print axioms index_spec
#print axioms selected
#print axioms original_nullity
#print axioms original_cap
#print axioms savings_eq
#print axioms original_formula
end PPR
