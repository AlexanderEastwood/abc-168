import Addition

/-!
An exponential estimate for the two-orientation overlap.
Taking a square root before summing keeps the Poisson generating
function strictly below the threshold needed for exponential decay.
-/
noncomputable section
namespace FareyProfile
open Real Filter Topology

private def w (a : ℝ) (k : ℕ) : ℝ := exp (-a/2) * (√2)^k

private theorem w_sq (a : ℝ) (k : ℕ) : (w a k)^2 = exp (-a) * 2^k := by
  unfold w
  rw [mul_pow, pow_right_comm (√2) k 2, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2),
    pow_two, ← Real.exp_add, show -a/2 + -a/2 = -a by ring]

private theorem flag_bound (a : ℝ) (i j : ℕ) :
    min 1 (exp (-a) * flag i j) ≤ w a i + w a j := by
  have hi : 0 ≤ w a i := by unfold w; positivity
  have hj : 0 ≤ w a j := by unfold w; positivity
  rcases le_total 1 (w a i + w a j) with h|h
  · exact (min_le_left _ _).trans h
  apply (min_le_right _ _).trans
  unfold flag
  rw [← mul_div_assoc,mul_add,← w_sq,← w_sq]
  nlinarith

private theorem w_mass (a : ℝ) :
    HasSum (fun k => mass a k * w a k) (exp ((√2 - 3/2)*a)) := by
  have h := (unit_mass (a * √2)).mul_left (exp ((√2 - 3/2)*a))
  rw [mul_one] at h
  convert h using 1
  funext k
  unfold mass w
  rw [← mul_assoc (exp _) (exp _), ← exp_add, mul_pow,
    show (√2 - 3/2)*a + -(a * √2) = -a + -a/2 by ring, exp_add]
  ring

private theorem pair_sum {f g : ℕ → ℝ} {s t : ℝ} (hf : HasSum f s) (hg : HasSum g t)
    (hf' : ∀ i, 0 ≤ f i) (hg' : ∀ i, 0 ≤ g i) :
    HasSum (fun z : ℕ × ℕ => f z.1 * g z.2) (s*t) := by
  have h := (hf.summable.mul_of_nonneg hg.summable hf' hg').hasSum
  rw [hf.mul_eq hg h]
  exact h

/-- The error term tends to zero even for very large total intensity. -/
theorem phi_error {a : ℝ} (ha : 0 ≤ a) :
    0 ≤ 1 - phi a ∧ 1 - phi a ≤ 2 * exp ((√2 - 3/2)*a) := by
  have wn (k : ℕ) : 0 ≤ mass a k * w a k := by
    exact mul_nonneg (mass_nn ha k) (by unfold w; positivity)
  have h := (pair_sum (w_mass a) (unit_mass a) wn (mass_nn ha)).add
    (pair_sum (unit_mass a) (w_mass a) (mass_nn ha) wn)
  rw [mul_one,one_mul, ← two_mul] at h
  let t := fun z : ℕ × ℕ => joint a z * min 1 (exp (-a) * flag z.1 z.2)
  have tpos (z : ℕ × ℕ) : 0 ≤ t z := mul_nonneg (joint_nn ha z)
    (le_min zero_le_one (by unfold flag; positivity))
  have tbound (z : ℕ × ℕ) : t z ≤ mass a z.1 * w a z.1 * mass a z.2 +
      mass a z.1 * (mass a z.2 * w a z.2) := by
    apply (mul_le_mul_of_nonneg_left (flag_bound a z.1 z.2) (joint_nn ha z)).trans
    unfold joint
    exact le_of_eq (by ring)
  rw [phi,sub_sub_cancel]
  refine ⟨tsum_nonneg tpos,?_⟩
  rw [← h.tsum_eq]
  exact (h.summable.of_nonneg_of_le tpos tbound).tsum_le_tsum tbound h.summable

theorem phi_tendsto : Tendsto phi atTop (𝓝 1) := by
  have hn : √2 - (3:ℝ)/2 < 0 := by
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]
  have he : Tendsto (fun a => 2 * exp ((√2 - 3/2)*a)) atTop (𝓝 0) := by
    simpa only [Function.comp_def, id_eq, mul_zero] using
      (Real.tendsto_exp_atBot.comp (tendsto_id.const_mul_atTop_of_neg hn)).const_mul (2:ℝ)
  have h : Tendsto (fun a => 1 - phi a) atTop (𝓝 0) :=
    squeeze_zero' ((eventually_ge_atTop (0:ℝ)).mono fun _ ha => (phi_error ha).1)
      ((eventually_ge_atTop (0:ℝ)).mono fun _ ha => (phi_error ha).2) he
  simpa only [sub_sub_cancel, sub_zero] using tendsto_const_nhds (x := (1:ℝ)) |>.sub h

end FareyProfile
#print axioms FareyProfile.phi_error
#print axioms FareyProfile.phi_tendsto
