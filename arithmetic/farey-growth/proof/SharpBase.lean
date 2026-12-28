import KernelBounds

/-! A weighted upper bound on the positive part of the unfurled profile. -/
noncomputable section
namespace FareyProfile.Growth
open Vary

private theorem weighted {x : ℝ} (hx : 0 < x) (hy : x ≤ 1) {n : ℕ} (hn : 381 ≤ n) :
    (1-x) * x^n ≤ 1/382 := by
  have hi : 1-x ≤ 1/x-1 := by rw [le_sub_iff_add_le,le_div_iff₀ hx]; nlinarith [sq_nonneg (x-1)]
  have hn' : (381:ℝ) ≤ n := by exact_mod_cast hn
  have hm : 382*(1-x) ≤ 1+(n:ℝ)*(1/x-1) := by
    linarith [mul_le_mul hn' hi (by linarith) (by positivity)]
  have ht := one_add_mul_le_pow (by linarith : -2 ≤ 1/x-1) n
  have hu := mul_le_mul_of_nonneg_right (hm.trans ht) (pow_nonneg hx.le n)
  rw [add_sub_cancel,← mul_pow,one_div,inv_mul_cancel₀ hx.ne',one_pow] at hu
  linarith

private theorem weighted_tent {x t b : ℝ} (hx : 0 < x) (hb : b = 106/10*t)
    (hp : 0 < b) {n : ℕ} (hn : 381 ≤ n) :
    swapTent 11 x t * (x/(107/10))^n ≤ b/11 * (b/(107/10))^n /382 := by
  have hlow : ((19/2+11/(11-1))*t-x)/11 = (b-x)/11 := by rw [hb]; ring
  unfold swapTent
  rw [hlow]
  by_cases hh : x ≤ b
  · have h1 := weighted (div_pos hx hp) ((div_le_one hp).mpr hh) hn
    have h2 := mul_le_mul_of_nonneg_left h1 (by positivity : 0 ≤ b/11 * (b/(107/10))^n)
    have ht : max 0 (min ((1-1/11)*(x-19/2*t)) ((b-x)/11)) ≤ (b-x)/11 :=
      max_le (by linarith) (min_le_right _ _)
    refine le_trans (mul_le_mul_of_nonneg_right ht (by positivity)) ?_
    rw [show x/(107/10) = (x/b)*(b/(107/10)) by field_simp,mul_pow]
    have hi : b*(1-x/b) = b-x := by field_simp
    rw [← hi]
    linarith only [h2]
  rw [max_eq_left (min_le_of_right_le (by linarith)),zero_mul]
  positivity

set_option exponentiation.threshold 500 in
private theorem tent_left {x t : ℝ} (hx : 0 < x) (ht : 127 ≤ t)
    {n : ℕ} (hn : 381 ≤ n) :
    swapArm 11 t x 1 * (x/(107/10))^n ≤ 7/10^11 := by
  have h1 := weighted_tent hx (b:=106/10) (t:=1) (by ring) (by norm_num) hn
  have h2 : ((106/10)/(107/10):ℝ)^n ≤ 3/100 :=
    (pow_le_pow_of_le_one (by norm_num) (by norm_num) hn).trans (by norm_num)
  have hu : t*(t-3)/(t^2-1) ≤ 1 :=
    (div_le_one (by nlinarith : 0 < t^2-1)).mpr (by linarith)
  have hv : 1/(t+1) ≤ 1/128 := one_div_le_one_div_of_le (by norm_num) (by linarith)
  have hw : t/(t-1) ≤ 127/126 := (div_le_iff₀ (by linarith : 0 < t-1)).mpr (by linarith)
  have hw' : 0 < t/(t-1) := div_pos (by linarith) (by linarith)
  let b := 106/10*(t/(t-1)*1)
  have hb : b ≤ 107/10 := by unfold b; linarith
  have hb' : 0 < b := by unfold b; positivity
  have h3 := weighted_tent hx (b:=b) (t:=t/(t-1)*1) rfl hb' hn
  have h4 : (b/(107/10))^n ≤ 1 := pow_le_one₀ (by positivity) ((div_le_one (by norm_num)).mpr hb)
  have h5 := mul_le_of_le_one_right (by positivity : 0 ≤ b/11) h4
  have h6 (y : ℝ) : 0 ≤ swapTent 11 x y * (x/(107/10))^n :=
    mul_nonneg (le_max_left _ _) (by positivity)
  have h7 := mul_le_of_le_one_left (h6 1) hu
  have h8 := mul_le_mul_of_nonneg_right hv (h6 (t/(t-1)*1))
  unfold swapArm
  linarith only [h1,h2,h3,h5,h7,h8,hb]

theorem weighted_base {q : ℕ} (hp : q.Prime) (hq : 127 ≤ q)
    {x : ℝ} (hx : 0 < x) (hu : x ≤ 107/10) :
    H (largePair q hp hq) 1 x ≤ -(1/(100*(q:ℝ)^7)) + 8/10^11*(107/10/x)^(3*q) := by
  have ht : (127:ℝ) ≤ q := by exact_mod_cast hq
  have hden : 0 < (q:ℝ)^6 - q^4 := by
    rw [show (q:ℝ)^6-q^4 = (q:ℝ)^4*((q:ℝ)^2-1) by ring]
    exact mul_pos (by positivity) (by nlinarith)
  have hR : 0 ≤ swapArm q 11 x 1 := by
    unfold swapArm
    apply mul_nonneg (by positivity)
    exact add_nonneg (mul_nonneg (by norm_num) (le_max_left _ _))
      (mul_nonneg (by norm_num) (le_max_left _ _))
  have hm : 1/(100*(q:ℝ)^7) ≤ 1/10^11 :=
    one_div_le_one_div_of_le (by norm_num) (by linarith [pow_le_pow_left₀ (by norm_num) ht 7])
  have hw : (x/(107/10))^(3*q) ≤ 1 := pow_le_one₀ (by positivity) ((div_le_one (by norm_num)).mpr hu)
  rw [H_one]
  change swapArm 11 q x 1 - swapArm q 11 x 1 ≤ _
  apply le_of_mul_le_mul_right _ (by positivity : 0 < (x/(107/10))^(3*q))
  have he : (107/10/x)^(3*q) * (x/(107/10))^(3*q) = 1 := by
    rw [← mul_pow,div_mul_div_cancel₀ hx.ne',div_self (by norm_num : (107:ℝ)/10 ≠ 0),one_pow]
  have hn := tent_left hx ht (by omega : 381 ≤ 3*q)
  have hno := mul_nonneg hR (by positivity : 0 ≤ (x/(107/10))^(3*q))
  have hm' := (mul_le_of_le_one_right (by positivity : 0 ≤ 1/(100*(q:ℝ)^7)) hw).trans hm
  linarith only [he, hn, hno, hm']

theorem sharp_base {q : ℕ} (hq : q.Prime) (hl : 127 ≤ q) (x : ℝ)
    (hx : 0 < x) (hu : x ≤ 115/10) :
    H (largePair q hq hl) 1 x ≤ -(1/(240*(q:ℝ)^7)) + (4/10^10)*(107/10/x)^(3*q) := by
  rcases le_total (107/10) x with h|h
  · exact (high_negative_wide hq hl h hu).trans (le_add_of_nonneg_right (by positivity))
  refine (weighted_base hq hl hx h).trans (add_le_add ?_ ?_)
  · have hp : 0 < (q:ℝ) := by exact_mod_cast hq.pos
    exact neg_le_neg (one_div_le_one_div_of_le (by positivity)
      (mul_le_mul_of_nonneg_right (by norm_num) (by positivity)))
  exact mul_le_mul_of_nonneg_right (by norm_num) (by positivity)

end FareyProfile.Growth
#print axioms FareyProfile.Growth.weighted_base
#print axioms FareyProfile.Growth.sharp_base
