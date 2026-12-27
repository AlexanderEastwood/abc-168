import PoissonLimit
import Assembly

/-! Linking the two finite inequalities to the large-prime regime.
The reciprocal-square mass vanishes exactly when the least prime grows. -/
noncomputable section
namespace FareyProfile
open Finset Filter Topology

theorem beta_term {m p : ℕ} (hp : p ∈ m.primeFactors) : (1/(p:ℝ))^2 ≤ beta m :=
  single_le_sum (f := fun t : ℕ => (1/(t:ℝ))^2) (fun _ _ => sq_nonneg _) hp

private theorem beta_min {m : ℕ} (hm : 2 < m) :
    (1/(m.minFac:ℝ))^2 ≤ beta m :=
  beta_term (Nat.mem_primeFactors.mpr
    ⟨Nat.minFac_prime (by omega),Nat.minFac_dvd m,by omega⟩)

theorem beta_positive {m : ℕ} (hm : 2 < m) : 0 < beta m := by
  have h := Nat.minFac_pos m
  exact lt_of_lt_of_le (by positivity) (beta_min hm)

variable {n : ℕ → ℕ} {d : ℕ → ℝ}

theorem beta_iff_minFac (hn : ∀ i, 2 < n i) :
    Tendsto (fun i => beta (n i)) atTop (𝓝 0) ↔
      Tendsto (fun i => (n i).minFac) atTop atTop := by
  constructor
  · intro hb
    apply tendsto_atTop.mpr
    intro k
    have hpos : 0 < (1/((k:ℝ)+1))^2 := by positivity
    filter_upwards [hb.eventually_lt_const hpos] with i hi
    by_contra! bad
    have hk : ((n i).minFac:ℝ) ≤ (k:ℝ) + 1 := by exact_mod_cast bad.le.trans (Nat.le_succ k)
    have h := one_div_le_one_div_of_le (by exact_mod_cast Nat.minFac_pos (n i)) hk
    exact hi.not_ge ((pow_le_pow_left₀ (by positivity) h 2).trans (beta_min (hn i)))
  · intro ht
    have hs : Summable (fun m : ℕ => (1/(m:ℝ))^2) := by
      simpa only [one_div, inv_pow] using (Real.summable_one_div_nat_pow.mpr (by decide : 1 < 2))
    apply Metric.tendsto_nhds.mpr
    intro ε he
    obtain ⟨s,hs'⟩ := summable_iff_vanishing_norm.mp hs ε he
    filter_upwards [ht.eventually_gt_atTop (s.sup id)] with i hi
    rw [dist_zero_right]
    apply hs' (n i).primeFactors
    apply disjoint_left.mpr
    intro p hp hs
    obtain ⟨hpr,hpd,_⟩ := Nat.mem_primeFactors.mp hp
    exact hi.not_ge ((Nat.minFac_le_of_dvd hpr.two_le hpd).trans (le_sup (f:=id) hs))

theorem three_limit (ha : Tendsto (fun i => alpha (n i)) atTop atTop)
    (hb : Tendsto (fun i => beta (n i)) atTop (𝓝 0))
    (h : ∀ i, |d i - phi (alpha (n i))| ≤ 7 * beta (n i)) :
    Tendsto d atTop (𝓝 1) := by
  have he : Tendsto (fun i => d i - phi (alpha (n i))) atTop (𝓝 0) := by
    rw [tendsto_iff_norm_sub_tendsto_zero]
    simp only [sub_zero,Real.norm_eq_abs]
    exact squeeze_zero (fun _ => abs_nonneg _) h (by simpa using hb.const_mul 7)
  simpa only [Function.comp_def,sub_add_cancel,zero_add] using he.add (phi_tendsto.comp ha)

theorem cubic_bound (m : ℕ) :
    ∑ p ∈ m.primeFactors, (1/(p:ℝ))^3 ≤ Real.sqrt (beta m) * beta m := by
  conv_rhs => rhs; unfold beta
  rw [Finset.mul_sum]
  apply sum_le_sum
  intro p hp
  rw [pow_succ' (1/(p:ℝ)) 2]
  exact mul_le_mul_of_nonneg_right (Real.le_sqrt_of_sq_le (beta_term hp)) (sq_nonneg _)

theorem fourth_ratio_limit (hn : ∀ i, 2 < n i)
    (hb : Tendsto (fun i => beta (n i)) atTop (𝓝 0))
    (h : ∀ i, |d i - beta (n i)| ≤ (9/2)*beta (n i)^2 +
      3*∑ p ∈ (n i).primeFactors, (1/(p:ℝ))^3) :
    Tendsto (fun i => d i / beta (n i)) atTop (𝓝 1) := by
  have he : Tendsto (fun i => (9/2)*beta (n i) + 3*Real.sqrt (beta (n i))) atTop (𝓝 0) := by
    simpa only [Real.sqrt_zero,mul_zero,zero_add] using
      (hb.const_mul (9/2)).add (hb.sqrt.const_mul 3)
  rw [tendsto_iff_norm_sub_tendsto_zero]
  refine squeeze_zero (fun _ => norm_nonneg _) ?_ he
  intro i
  have hpos := beta_positive (hn i)
  rw [Real.norm_eq_abs,div_sub_one hpos.ne',abs_div,abs_of_pos hpos,div_le_iff₀ hpos]
  linarith only [h i,cubic_bound (n i)]

end FareyProfile
#print axioms FareyProfile.beta_iff_minFac
#print axioms FareyProfile.three_limit
#print axioms FareyProfile.fourth_ratio_limit
