import FourBounds

/-! A pointwise lower bound for the oriented three-digit distribution. -/
noncomputable section
namespace FareyProfile
open Real FareyMoment.Digits PairedSite

private theorem tilt_factor {r : ℝ} (hr : 0 ≤ r) (hu : r ≤ 1/3) :
    exp (-2*r) ≤ baseWeight r := by
  have ha : 0 ≤ 1 - 2*r - 2*r^2 := by nlinarith
  have h : 1 ≤ (1+r)^2 * baseWeight r := by
    unfold baseWeight
    linarith only [mul_nonneg hr ha, mul_nonneg (pow_nonneg hr 4) (show 0 ≤ 1+r by positivity)]
  have he : (1+r)^2 ≤ exp (2*r) := by
    rw [two_mul,exp_add,← pow_two]
    exact pow_le_pow_left₀ (by positivity) (by linarith [add_one_le_exp r]) _
  rw [neg_mul,exp_neg,inv_eq_one_div,div_le_iff₀ (exp_pos _),mul_comm]
  exact h.trans (mul_le_mul_of_nonneg_right he (factor_est hr hu).1)

private theorem tilt_floor {l : List ℝ} (h : Good l) :
    exp (-2*l.sum) ≤ floorMass l := by
  induction l with
  | nil => simp [floorMass]
  | cons r l ih =>
    obtain ⟨hr,hu⟩ := h r (by simp)
    rw [List.sum_cons,mul_add,exp_add,
      show floorMass (r::l) = baseWeight r * floorMass l by simp [floorMass]]
    exact mul_le_mul (tilt_factor hr hu) (ih (fun x hx => h x (by simp [hx])))
      (exp_pos _).le (factor_est hr hu).1

theorem tilt_baseline {n : ℕ} [NeZero n] (hn : 2 < n) (ho : Odd n) (x : Primitive n) :
    uniformWeight n * exp (-2*alpha n) ≤ (localCount x:ℝ)/(n:ℝ)^3 := by
  obtain ⟨S,⟨t⟩⟩ := @all_models n (by omega) ho ‹NeZero n›
  have good : Good (rates S) := (group S).good
  have hstat : (group S).μ (t.E x) = uniformWeight n := t.stat x
  rw [← t.word x, ← hstat, ← t.mean, Block.oriented]
  apply mul_le_mul_of_nonneg_left _ ((group S).nn _)
  refine (tilt_floor good).trans (le_trans ?_ ((group S).dom true (t.E x)))
  exact le_mul_of_one_le_right (mass_est good).1 (one_le_pow₀ (by norm_num))

end FareyProfile
#print axioms FareyProfile.tilt_baseline
