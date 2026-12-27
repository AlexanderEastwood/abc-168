import FourBounds

/-!
Upper and lower bounds on the total variation of an oriented distribution
after averaging both signs. No invariance assumption on the weight w is
needed. The factor two accounts for the two terms in the orbit average.
-/
noncomputable section
namespace FareyProfile

open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

variable {n : ℕ} [NeZero n]

private theorem symm_total (a : Primitive n → ℝ) (hs : ∑ z, a z = 1) :
    ∑ z, symmetrize primitiveNeg a z = 1 := by
  have h : (∑ z, a (primitiveNeg z)) = 1 := (Equiv.sum_comp (orient false) a).trans hs
  unfold symmetrize
  rw [← sum_div, sum_add_distrib, hs, h]
  norm_num

private theorem tilt_scalar {a b μ x y c : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hm : 0 ≤ μ) (hx : 0 < x) (hy : 0 < y) (hc : 0 < c) :
    min ((a+b)/2) μ ≤
      (c/2*(a*x) + (μ/x)/c) + (c/2*(b*y) + (μ/y)/c) := by
  have small (w : ℝ) (hw : 0 < w) (h : c*w < 1) : μ ≤ (μ/w)/c := by
    apply (le_div_iff₀ hc).mpr
    apply (le_div_iff₀ hw).mpr
    rw [mul_assoc]
    exact mul_le_of_le_one_right hm h.le
  have h₁ : 0 ≤ c/2*(a*x) := by positivity
  have h₂ : 0 ≤ c/2*(b*y) := by positivity
  have h₃ : 0 ≤ (μ/x)/c := by positivity
  have h₄ : 0 ≤ (μ/y)/c := by positivity
  rcases lt_or_ge (c*x) 1 with h|h
  · apply (min_le_right _ _).trans
    linarith [small x hx h]
  rcases lt_or_ge (c*y) 1 with k|k
  · apply (min_le_right _ _).trans
    linarith [small y hy k]
  apply (min_le_left _ _).trans
  linarith [mul_le_mul_of_nonneg_left h ha, mul_le_mul_of_nonneg_left k hb]

theorem tilt_lower (a : Primitive n → ℝ) (ha : ∀ z, 0 ≤ a z) (hs : ∑ z, a z = 1)
    (w : Primitive n → ℝ) (hw : ∀ z, 0 < w z) (c : ℝ) (hc : 0 < c) :
    1 - (c * ∑ z, a z*w z) - (2/c) * (∑ z, uniformWeight n / w z) ≤
      tv (symmetrize primitiveNeg a) (fun _ => uniformWeight n) := by
  have hm : 0 ≤ uniformWeight n := by unfold uniformWeight; positivity
  let f := fun z => c/2*(a z*w z) + (uniformWeight n / w z) / c
  have h (z) : min (symmetrize primitiveNeg a z) (uniformWeight n) ≤
      f z + f (primitiveNeg z) :=
    tilt_scalar (ha z) (ha _) hm (hw _) (hw _) hc
  have hsum := sum_le_sum (s := univ) fun z _ => h z
  have he : (∑ z, f (primitiveNeg z)) = ∑ z, f z := Equiv.sum_comp (orient false) f
  rw [Fourth.overlap (symmetrize primitiveNeg a) (fun _ => uniformWeight n) (symm_total a hs) (stat_sum n),
    sum_add_distrib, he] at hsum
  dsimp only [f] at hsum
  rw [sum_add_distrib, ← mul_sum, ← sum_div] at hsum
  rw [div_eq_mul_inv _ c] at hsum
  rw [div_eq_mul_inv (2:ℝ) c]
  linarith

theorem tilt_upper (a : Primitive n → ℝ) (hs : ∑ z, a z = 1)
    (r : ℝ) (hr : r ≤ 1) (hl : ∀ z, uniformWeight n * r ≤ a z) :
    tv (symmetrize primitiveNeg a) (fun _ => uniformWeight n) ≤ 1-r := by
  have hm : 0 ≤ uniformWeight n := by unfold uniformWeight; positivity
  have h (z : Primitive n) : uniformWeight n * r ≤
      min (symmetrize primitiveNeg a z) (uniformWeight n) := by
    refine le_min ?_ (mul_le_of_le_one_right hm hr)
    rw [symmetrize]
    linarith [hl z,hl (primitiveNeg z)]
  have hsum := sum_le_sum (s := univ) fun z _ => h z
  rw [Fourth.overlap (symmetrize primitiveNeg a) (fun _ => uniformWeight n) (symm_total a hs) (stat_sum n),
    ← sum_mul, stat_sum n] at hsum
  linarith

end FareyProfile
#print axioms FareyProfile.tilt_lower
#print axioms FareyProfile.tilt_upper
