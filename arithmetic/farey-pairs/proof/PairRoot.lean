import PairBridge

/-! The sign crossing for the infinite family (11,q), with q at least 127. -/
noncomputable section
namespace FareyProfile.Vary

def largePair (q : ℕ) (hq : q.Prime) (hl : 127 ≤ q) : Pair :=
  ⟨11,q,by decide,hq,by decide,by omega⟩

namespace LargeRoot

private def c (t : ℝ) := 106/10 * (t/(t-1))
private def k (t : ℝ) := (19/2+t/(t-1))*(11/10)
private def L (t : ℝ) := 11 * (11^6-11^4) * (t+1)
private def R (t : ℝ) := 12 * t * (t^6-t^4)
private def ordinary (t x : ℝ) :=
  (1/(11^6-11^4)) * (t*(t-3)/(t^2-1) * swapTent 11 x 1)

private theorem ratio {t : ℝ} (ht : 127 ≤ t) :
    1 < t/(t-1) ∧ t/(t-1) ≤ 127/126 := by
  have h : 0 < t-1 := by linarith
  rw [lt_div_iff₀ h,div_le_iff₀ h]
  constructor <;> linarith

private theorem ranges {t : ℝ} (ht : 127 ≤ t) :
    106/10 < c t ∧ c t ≤ 107/10 ∧ 114/10 < k t ∧ k t ≤ 12 := by
  obtain ⟨h,h'⟩ := ratio ht
  unfold c k
  refine ⟨?_,?_,?_,?_⟩ <;> linarith

private theorem scale {t : ℝ} (ht : 127 ≤ t) :
    0 < L t ∧ L t < R t ∧ L t * (t-1) ≤ R t := by
  have ht1 : 0 < t-1 := by linarith
  have ht2 : 0 < t+1 := by linarith
  have hL : 0 < L t := by unfold L; norm_num; linarith
  have hprod : L t * (t-1) ≤ R t := by
    have h5 : (127:ℝ)^5 ≤ t^5 := pow_le_pow_left₀ (by norm_num) ht 5
    rw [R,L,show 12*t*(t^6-t^4) = 12*t^5*(t+1)*(t-1) by ring]
    exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right (by linarith) ht2.le) ht1.le
  exact ⟨hL,(lt_mul_of_one_lt_right hL (by linarith : 1 < t-1)).trans_le hprod,hprod⟩

private theorem base_low {t : ℝ} (ht : 127 ≤ t) (x : ℝ) :
    0 ≤ ordinary t x := by
  have h1 : 0 < t := by linarith
  have h2 : 0 < t-3 := by linarith
  have h3 : 0 < t^2-1 := by nlinarith
  have h4 : 0 ≤ swapTent 11 x 1 := le_max_left _ _
  unfold ordinary
  exact mul_nonneg (by norm_num) (mul_nonneg (by positivity) h4)

private theorem base_zero {t x : ℝ} (hx : 106/10 ≤ x) : ordinary t x = 0 := by
  have hz : swapTent 11 x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  rw [ordinary,hz,mul_zero,mul_zero]

private theorem eleven {t x : ℝ} (ht : 127 ≤ t) (hx : 1055/100 ≤ x) :
    swapTent 11 x (t/(t-1)*1) = max 0 (c t - x) / 11 := by
  have h := (ratio ht).2
  rw [swapTent,mul_one,min_eq_right (by norm_num; linarith)]
  rw [show (19/2+11/(11-1):ℝ)*(t/(t-1)) = c t by unfold c; ring]
  rcases le_total 0 (c t - x) with hu|hu
  · rw [max_eq_right hu,max_eq_right (by positivity)]
  rw [max_eq_left hu,max_eq_left (div_nonpos_of_nonpos_of_nonneg hu (by norm_num)),zero_div]

private theorem shifted {t x : ℝ} (ht : 127 ≤ t) (hx : 1055/100 ≤ x) (hu : x ≤ 114/10) :
    swapTent t x (11/(11-1)*1) = (k t - x) / t := by
  obtain ⟨_,_,hk,hk'⟩ := ranges ht
  have ht0 : 0 < t := by linarith
  have h1 : (1:ℝ)/2 ≤ 1-1/t := by
    have h2 : 1/t ≤ 1/2 := one_div_le_one_div_of_le (by norm_num) (by linarith)
    linarith
  have h2 : 1/10 ≤ x-19/2*(11/10) := by linarith
  have h3 := mul_le_mul h1 h2 (by norm_num) (by linarith)
  have h4 : (k t - x)/t ≤ (1-1/t)*(x-19/2*(11/10)) := by
    apply le_trans _ h3
    rw [div_le_iff₀ ht0]
    linarith
  rw [swapTent,show (11/(11-1)*1:ℝ) = 11/10 by norm_num,← k,min_eq_right h4,
    max_eq_right (div_nonneg (by linarith) ht0.le)]

private theorem formula {q : ℕ} (hq : q.Prime) (hl : 127 ≤ q)
    {x : ℝ} (hx : 1055/100 ≤ x) (hu : x ≤ 114/10) :
    H (largePair q hq hl) 1 x =
      ordinary q x + (max 0 (c q-x)/L q - (k q-x)/R q) := by
  have ht : (127:ℝ) ≤ q := by exact_mod_cast hl
  have ht0 : 0 < (q:ℝ) := by linarith
  have hq0 : swapTent q x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    apply div_nonpos_of_nonpos_of_nonneg _ ht0.le
    linarith [(ratio ht).2]
  rw [H_one]
  change swapArm 11 q x 1 - swapArm q 11 x 1 = _
  rw [swapArm,swapArm,hq0,mul_zero,zero_add,eleven ht hx,shifted ht hx hu,
    ordinary,L,R]
  simp only [div_eq_mul_inv,mul_inv_rev]
  ring

private theorem crossing {t : ℝ} (ht : 127 ≤ t) :
    ∃ ρ : ℝ, 106/10 < ρ ∧ ρ < c t ∧
      (c t - ρ) * R t = (k t - ρ) * L t := by
  obtain ⟨hL,hLR,hprod⟩ := scale ht
  obtain ⟨hc,hc',hk,hk'⟩ := ranges ht
  have hden := sub_pos.mpr hLR
  refine ⟨(c t * R t - k t * L t) / (R t - L t),?_,?_,?_⟩
  · rw [lt_div_iff₀ hden]
    have h1 := mul_le_mul_of_nonneg_left hprod (sub_nonneg.mpr hc.le)
    have he : (c t - 106/10)*(L t*(t-1)) = (106/10)*L t := by
      have h : 0 < t-1 := by linarith
      unfold c
      field_simp
      ring
    have h2 : k t * L t ≤ 12 * L t := mul_le_mul_of_nonneg_right hk' hL.le
    linarith only [hL,h1,he,h2]
  · rw [div_lt_iff₀ hden]
    have h1 := mul_lt_mul_of_pos_right (by linarith : c t < k t) hL
    linarith only [h1]
  field_simp
  ring

end LargeRoot
open LargeRoot

theorem large_root {q : ℕ} (hq : q.Prime) (hl : 127 ≤ q) :
    ∃ ρ : ℝ, 106/10 < ρ ∧ ρ ≤ 107/10 ∧ H (largePair q hq hl) 1 ρ = 0 ∧
      (∀ x : ℝ, 1055/100 ≤ x → x < ρ → 0 < H (largePair q hq hl) 1 x) ∧
      (∀ x : ℝ, ρ < x → x ≤ 114/10 → H (largePair q hq hl) 1 x < 0) := by
  have ht : (127:ℝ) ≤ q := by exact_mod_cast hl
  obtain ⟨ρ,hρ,hρc,eq⟩ := crossing ht
  obtain ⟨hL,hLR,_⟩ := scale ht
  have hR := hL.trans hLR
  obtain ⟨_,hc,hk,_⟩ := ranges ht
  have hu := hρc.le.trans hc
  refine ⟨ρ,hρ,hu,?_,?_,?_⟩
  · rw [formula hq hl (by linarith : 1055/100 ≤ ρ) (by linarith),
      base_zero hρ.le,zero_add,max_eq_right (sub_nonneg.mpr hρc.le),sub_eq_zero]
    exact (div_eq_div_iff hL.ne' hR.ne').mpr eq
  · intro x hx hxρ
    rw [formula hq hl hx (by linarith),max_eq_right (sub_nonneg.mpr (hxρ.trans hρc).le)]
    apply add_pos_of_nonneg_of_pos (base_low ht _)
    rw [sub_pos,div_lt_div_iff₀ hR hL]
    have h := mul_pos (sub_pos.mpr hxρ) (sub_pos.mpr hLR)
    linarith only [eq,h]
  · intro x hxρ hx
    rw [formula hq hl (by linarith : 1055/100 ≤ x) hx,base_zero (hρ.trans hxρ).le,
      zero_add,sub_neg,div_lt_div_iff₀ hL hR]
    rcases le_total x (c q) with h|h
    · rw [max_eq_right (sub_nonneg.mpr h)]
      have hh := mul_pos (sub_pos.mpr hxρ) (sub_pos.mpr hLR)
      linarith only [eq,hh]
    rw [max_eq_left (sub_nonpos.mpr h),zero_mul]
    exact mul_pos (sub_pos.mpr (hx.trans_lt hk)) hL

end FareyProfile.Vary
#print axioms FareyProfile.Vary.large_root
