import PairRoot

/-! Uniform bounds for the one-factor kernel in the (11,q) family. -/
noncomputable section
namespace FareyProfile.Growth
open Vary

private theorem denom {t : ℝ} (ht : 127 ≤ t) : 10^10 < t^6-t^4 := by
  have h1 : (127:ℝ)^4 ≤ t^4 := pow_le_pow_left₀ (by norm_num) ht 4
  have h2 : (127:ℝ)^2 ≤ t^2 := pow_le_pow_left₀ (by norm_num) ht 2
  have h3 := mul_le_mul h1 (show (127:ℝ)^2-1 ≤ t^2-1 by linarith) (by norm_num) (by positivity)
  linarith only [h3]

private theorem multiplier {t : ℝ} (ht : 127 ≤ t) :
    1 < t/(t-1) ∧ t/(t-1) ≤ 127/126 := by
  have h : 0 < t-1 := by linarith
  rw [lt_div_iff₀ h,div_le_iff₀ h]
  constructor <;> linarith

private theorem unit_lower {t : ℝ} (ht : 127 ≤ t) : 1/2 ≤ t*(t-3)/(t^2-1) := by
  rw [le_div_iff₀ (by nlinarith : 0 < t^2-1)]
  nlinarith

private theorem right_nonneg {t : ℝ} (ht : 127 ≤ t) (x : ℝ) :
    0 ≤ swapArm t 11 x 1 := by
  have hu : 0 < t^6-t^4 := lt_trans (by norm_num) (denom ht)
  unfold swapArm
  apply mul_nonneg (by positivity)
  exact add_nonneg (mul_nonneg (by norm_num) (le_max_left _ _))
    (mul_nonneg (by norm_num) (le_max_left _ _))

private theorem right_small {t x : ℝ} (ht : 127 ≤ t) (hx : 19/2 < x) :
    swapArm t 11 x 1 < (x-19/2)/10^10 := by
  have ht0 : 0 < t := by linarith
  have ht1 : 0 < 1-1/t := sub_pos.mpr ((div_lt_one ht0).mpr (by linarith))
  have hx0 : 0 < x-19/2 := by linarith
  have small {a : ℝ} (ha : 1 ≤ a) : swapTent t x a ≤ x-19/2 := by
    apply max_le hx0.le
    apply min_le_of_left_le
    apply (mul_le_mul_of_nonneg_left (by linarith : x-19/2*a ≤ x-19/2) ht1.le).trans
    exact mul_le_of_le_one_left hx0.le (by linarith [one_div_pos.mpr ht0])
  have hden := denom ht
  have hden0 : 0 < t^6-t^4 := lt_trans (by norm_num) hden
  unfold swapArm
  rw [one_div,inv_mul_eq_div]
  refine lt_of_le_of_lt (div_le_div_of_nonneg_right ?_ hden0.le)
    (div_lt_div_of_pos_left hx0 (by norm_num) hden)
  linarith only [small le_rfl,small (by norm_num : (1:ℝ) ≤ 11/(11-1)*1),hx0]

theorem low_positive {q : ℕ} (hq : q.Prime) (hl : 127 ≤ q) {x : ℝ}
    (ha : 19/2 < x) (hb : x ≤ 1055/100) : 0 < H (largePair q hq hl) 1 x := by
  have ht : (127:ℝ) ≤ q := by exact_mod_cast hl
  have h1 : (x-19/2)/250 ≤ swapTent 11 x 1 := by
    apply le_trans _ (le_max_right _ _)
    apply le_min <;> norm_num <;> linarith
  have h2 := mul_le_mul (unit_lower ht) h1 (by linarith) (by linarith [unit_lower ht])
  have ht0 : 0 < (q:ℝ) := by linarith
  have hp : 0 ≤ 1/((q:ℝ)+1)*swapTent 11 x (q/(q-1:ℝ)*1) :=
    mul_nonneg (by positivity) (le_max_left _ _)
  rw [H_one,sub_pos]
  change swapArm q 11 x 1 < swapArm 11 q x 1
  apply (right_small ht ha).trans
  unfold swapArm
  linarith only [h2,hp,ha]

private theorem left_zero {t x : ℝ} (ht : 127 ≤ t) (ha : 107/10 ≤ x) :
    swapArm 11 t x 1 = 0 := by
  have h1 : swapTent 11 x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h2 : swapTent 11 x (t/(t-1)*1) = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith [(multiplier ht).2]
  rw [swapArm,h1,h2,mul_zero,mul_zero,add_zero,mul_zero]

theorem high_nonpos {q : ℕ} (hq : q.Prime) (hl : 127 ≤ q) {x : ℝ}
    (ha : 107/10 ≤ x) : H (largePair q hq hl) 1 x ≤ 0 := by
  have ht : (127:ℝ) ≤ q := by exact_mod_cast hl
  rw [H_one,sub_nonpos]
  change swapArm 11 q x 1 ≤ swapArm q 11 x 1
  rw [left_zero ht ha]
  exact right_nonneg ht x

private theorem negative_bound {q : ℕ} (hq : q.Prime) (hl : 127 ≤ q) {x m : ℝ}
    (ha : 107/10 ≤ x) (hm : 100 ≤ m) (hb : 12/m ≤ 231/20-x) :
    H (largePair q hq hl) 1 x ≤ -(1/(m*(q:ℝ)^7)) := by
  have ht : (127:ℝ) ≤ q := by exact_mod_cast hl
  have ht0 : 0 < (q:ℝ) := by linarith
  have hm0 : 0 < m := by linarith
  have hden0 : 0 < (q:ℝ)^6-q^4 := lt_trans (by norm_num) (denom ht)
  have hshift : (12/m)/q ≤ swapTent q x (11/(11-1)*1) := by
    apply le_trans _ (le_max_right _ _)
    apply le_min
    · have h1 : (1:ℝ)/2 ≤ 1-1/q := by
        have h : 1/(q:ℝ) ≤ 1/2 := one_div_le_one_div_of_le (by norm_num) (by linarith)
        linarith
      have h2 : 1/4 ≤ x-19/2*(11/(11-1)*1) := by linarith
      refine le_trans ?_ (mul_le_mul h1 h2 (by norm_num) (by linarith))
      rw [div_le_iff₀ ht0]
      linarith only [ht,hb,ha]
    · exact div_le_div_of_nonneg_right (by linarith only [hb,(multiplier ht).1]) ht0.le
  have hother : 0 ≤ 11*(11-3)/(11^2-1) * swapTent q x 1 :=
    mul_nonneg (by norm_num) (le_max_left _ _)
  rw [H_one]
  change swapArm 11 q x 1 - swapArm q 11 x 1 ≤ _
  rw [left_zero ht ha,zero_sub,neg_le_neg_iff,swapArm]
  calc
    _ = 1/((q:ℝ)^6) * (1/(11+1) * ((12/m)/q)) := by field_simp; norm_num
    _ ≤ _ := by
      refine mul_le_mul ?_ ?_ (by positivity) (by positivity)
      · exact one_div_le_one_div_of_le hden0 (sub_le_self _ (by positivity))
      linarith only [hshift,hother]

theorem high_negative {q : ℕ} (hq : q.Prime) (hl : 127 ≤ q) {x : ℝ}
    (ha : 107/10 ≤ x) (hb : x ≤ 114/10) :
    H (largePair q hq hl) 1 x ≤ -(1/(100*(q:ℝ)^7)) :=
  negative_bound hq hl ha le_rfl (by linarith)

theorem high_negative_wide {q : ℕ} (hq : q.Prime) (hl : 127 ≤ q) {x : ℝ}
    (ha : 107/10 ≤ x) (hb : x ≤ 115/10) :
    H (largePair q hq hl) 1 x ≤ -(1/(240*(q:ℝ)^7)) :=
  negative_bound hq hl ha (by norm_num) (by linarith)

/-- A global upper bound, including shifted arguments outside the score window. -/
theorem kernel_upper {q : ℕ} (hq : q.Prime) (hl : 127 ≤ q) (x : ℝ) :
    H (largePair q hq hl) 1 x ≤ 1 / 10^7 := by
  have ht : (127:ℝ) ≤ q := by exact_mod_cast hl
  have ht0 : 0 < (q:ℝ) := by linarith
  have hh (s : ℝ) (hs : s ≤ 127/126) : swapTent 11 x s ≤ 1/10 := by
    apply max_le (by norm_num)
    apply le_of_not_gt
    intro h
    obtain ⟨h1,h2⟩ := lt_min_iff.mp h
    linarith
  have ha := hh 1 (by norm_num)
  have hb := hh (q/(q-1:ℝ)*1) (by rw [mul_one]; exact (multiplier ht).2)
  have huv : (q:ℝ)*(q-3)/(q^2-1) ≤ 1 :=
    (div_le_one (by nlinarith : (0:ℝ) < (q:ℝ)^2-1)).mpr (by nlinarith)
  have hv : 1/((q:ℝ)+1) ≤ 1/2 := one_div_le_one_div_of_le (by norm_num) (by linarith)
  have h1 := mul_le_mul_of_nonneg_left ha (le_trans (by norm_num) (unit_lower ht))
  have h2 := mul_le_mul_of_nonneg_left hb (by positivity : 0 ≤ 1/((q:ℝ)+1))
  rw [H_one]
  change swapArm 11 q x 1 - swapArm q 11 x 1 ≤ _
  apply (sub_le_self _ (right_nonneg ht x)).trans
  unfold swapArm
  linarith only [h1,h2,huv,hv]

end FareyProfile.Growth
#print axioms FareyProfile.Growth.low_positive
#print axioms FareyProfile.Growth.high_nonpos
#print axioms FareyProfile.Growth.high_negative
#print axioms FareyProfile.Growth.high_negative_wide
#print axioms FareyProfile.Growth.kernel_upper
