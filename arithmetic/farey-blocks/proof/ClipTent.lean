import Mathlib

/-!
The loss in clipping the mean of a two-point law versus averaging its
clipped values. Only a threshold strictly between the atoms contributes.
-/
namespace FareyProfile
noncomputable section

def clipGap (r l h t : ℝ) :=
  min t ((1-r)*l+r*h) - ((1-r)*min t l+r*min t h)

variable {r l h t : ℝ}

theorem clipGap_tent (hr : 0 < r) (hr' : r < 1) (hlh : l < h) (t : ℝ) :
    clipGap r l h t = max 0 (min ((1-r)*(t-l)) (r*(h-t))) := by
  have hs := sub_pos.mpr hr'
  have h1 : l ≤ (1-r)*l + r*h := by
    linarith only [mul_pos hr (sub_pos.mpr hlh)]
  have h2 : (1-r)*l + r*h ≤ h := by
    linarith only [mul_pos hs (sub_pos.mpr hlh)]
  unfold clipGap
  rcases le_total t l with htl | hlt
  · have left : (1-r)*(t-l) ≤ 0 :=
      mul_nonpos_of_nonneg_of_nonpos hs.le (sub_nonpos.mpr htl)
    rw [min_eq_left (htl.trans h1),min_eq_left htl,min_eq_left (htl.trans hlh.le),
      max_eq_left ((min_le_left _ _).trans left)]
    ring
  rcases le_total h t with hht | hth
  · have right : r*(h-t) ≤ 0 :=
      mul_nonpos_of_nonneg_of_nonpos hr.le (sub_nonpos.mpr hht)
    rw [min_eq_right (h2.trans hht),min_eq_right (hlh.le.trans hht),min_eq_right hht,
      max_eq_left ((min_le_right _ _).trans right),sub_self]
  have pos := le_min (mul_nonneg hs.le (sub_nonneg.mpr hlt))
    (mul_nonneg hr.le (sub_nonneg.mpr hth))
  rw [max_eq_right pos,min_eq_right hlt,min_eq_left hth,← min_sub_sub_right]
  congr 1 <;> ring

theorem clipGap_positive_iff (hr : 0 < r) (hr' : r < 1) (hlh : l < h) (t : ℝ) :
    0 < clipGap r l h t ↔ l < t ∧ t < h := by
  rw [clipGap_tent hr hr' hlh,lt_max_iff,lt_min_iff,
    mul_pos_iff_of_pos_left (sub_pos.mpr hr'),mul_pos_iff_of_pos_left hr,
    sub_pos,sub_pos]
  simp

private theorem dyadic_step (ht : 0 < t) {i j : ℤ} (hij : i < j) :
    2 * (t * 2^i) ≤ t * 2^j := by
  have h := zpow_le_zpow_right₀ (by norm_num : (1:ℝ) ≤ 2)
    (show i+1 ≤ j by omega)
  rw [zpow_add₀ (by norm_num : (2:ℝ) ≠ 0),zpow_one] at h
  exact le_trans (le_of_eq (by ring)) (mul_le_mul_of_nonneg_left h ht.le)

theorem clipGap_dyadic_unique (hr : 0 < r) (hr' : r < 1) (hlh : l < h)
    (hl : 0 < l) (hh : h < 2*l) {i j : ℤ}
    (hi : 0 < clipGap r l h (t * 2^i)) (hj : 0 < clipGap r l h (t * 2^j)) :
    i = j := by
  obtain ⟨hi1,hi2⟩ := (clipGap_positive_iff hr hr' hlh _).mp hi
  obtain ⟨hj1,hj2⟩ := (clipGap_positive_iff hr hr' hlh _).mp hj
  have ht : 0 < t := pos_of_mul_pos_left (hl.trans hi1) (by positivity)
  rcases lt_trichotomy i j with h|h|h
  · linarith only [hi1,hj2,hh,dyadic_step ht h]
  · exact h
  · linarith only [hj1,hi2,hh,dyadic_step ht h]

end
end FareyProfile
#print axioms FareyProfile.clipGap_tent
#print axioms FareyProfile.clipGap_positive_iff
#print axioms FareyProfile.clipGap_dyadic_unique
