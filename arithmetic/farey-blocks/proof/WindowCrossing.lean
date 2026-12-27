import WindowKernel

/-!
Locate the exact zero of the 7/11 comparison with multiplier one. For
a general multiplier t ≥ 1 the zero moves to swapRoot*t. Both arms can
vanish outside the active interval, so the strict lower endpoint matters.
-/
noncomputable section
namespace FareyProfile

def swapRoot : ℝ := 264743569 / 22645020
def swapSlope : ℝ := 377417 / 3897769186080

theorem swap_root_bounds : 58/5 < swapRoot ∧ swapRoot < 293/25 := by
  norm_num [swapRoot]

theorem swap_slope_pos : 0 < swapSlope := by norm_num [swapSlope]

private def ordDiff (z t : ℝ) :=
  (1/(7^6-7^4))*(11*(11-3)/(11^2-1))*swapTent 7 z t -
  (1/(11^6-11^4))*(7*(7-3)/(7^2-1))*swapTent 11 z t

private def flatDiff (z t : ℝ) :=
  (1/(7^6-7^4))*(1/(11+1))*swapTent 7 z (11/(11-1)*t) -
  (1/(11^6-11^4))*(1/(7+1))*swapTent 11 z (7/(7-1)*t)

private theorem split_arms (z t : ℝ) :
    swapArm 7 11 z t - swapArm 11 7 z t = ordDiff z t + flatDiff z t := by
  unfold swapArm ordDiff flatDiff
  ring

private theorem scaled_lt {u v a b c d : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (ha : 0 < u*a) (hb : 0 < u*b) (hc : v*c < u*a) (hd : v*d < u*b) :
    v*max 0 (min c d) < u*max 0 (min a b) := by
  rw [mul_max_of_nonneg _ _ hv,mul_max_of_nonneg _ _ hu,mul_zero,mul_zero,
    mul_min_of_nonneg _ _ hu,mul_min_of_nonneg _ _ hv]
  exact (max_lt (lt_min ha hb) (min_lt_min hc hd)).trans_le (le_max_right _ _)

private theorem ord_pos {z t : ℝ} (ht : 1 ≤ t) (hl : 19/2*t < z)
    (hu : z < 32/3*t) : 0 < ordDiff z t := by
  unfold ordDiff swapTent
  apply sub_pos.mpr
  apply scaled_lt <;> norm_num <;> linarith

private theorem ord_zero {z t : ℝ} (ht : 1 ≤ t) (hu : 32/3*t ≤ z) :
    ordDiff z t = 0 := by
  have h7 : swapTent 7 z t = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h11 : swapTent 11 z t = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  simp [ordDiff,h7,h11]

private theorem flat_pos {z t : ℝ} (ht : 1 ≤ t) (hl : 209/20*t < z)
    (hu : z < swapRoot*t) : 0 < flatDiff z t := by
  unfold swapRoot at hu
  unfold flatDiff swapTent
  apply sub_pos.mpr
  apply scaled_lt <;> norm_num <;> linarith

private theorem flat_zero {z t : ℝ} (ht : 1 ≤ t) (hu : z ≤ 209/20*t) :
    flatDiff z t = 0 := by
  have h7 : swapTent 7 z (11/(11-1)*t) = 0 := by
    apply max_eq_left
    apply min_le_of_left_le
    norm_num
    linarith
  have h11 : swapTent 11 z (7/(7-1)*t) = 0 := by
    apply max_eq_left
    apply min_le_of_left_le
    norm_num
    linarith
  simp only [flatDiff,h7,h11,mul_zero,sub_zero]

theorem swap_arm_before {z t : ℝ} (ht : 1 ≤ t) (hl : 19/2*t < z)
    (hu : z < swapRoot*t) : swapArm 11 7 z t < swapArm 7 11 z t := by
  rw [← sub_pos,split_arms]
  rcases le_or_gt z (209/20*t) with h|h
  · rw [flat_zero ht h,add_zero]
    exact ord_pos ht hl (by linarith)
  have hflat := flat_pos ht h hu
  rcases lt_or_ge z (32/3*t) with h'|h'
  · exact add_pos (ord_pos ht hl h') hflat
  rw [ord_zero ht h',zero_add]
  exact hflat

theorem swap_arm_line {z t : ℝ} (ht : 1 ≤ t) (hl : 56/5*t ≤ z)
    (hu : z ≤ 176/15*t) :
    swapArm 7 11 z t - swapArm 11 7 z t = swapSlope*(swapRoot*t-z) := by
  rw [split_arms,ord_zero ht (by linarith),zero_add]
  have h7 : swapTent 7 z (11/(11-1)*t) = ((19/2+7/(7-1))*(11/(11-1)*t)-z)/7 := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  have h11 : swapTent 11 z (7/(7-1)*t) = ((19/2+11/(11-1))*(7/(7-1)*t)-z)/11 := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  rw [flatDiff,h7,h11,swapSlope,swapRoot]
  ring

theorem swap_arm_after {z t : ℝ} (ht : 1 ≤ t) (hl : swapRoot*t < z)
    (hu : z < 12*t) : swapArm 7 11 z t < swapArm 11 7 z t := by
  rcases le_or_gt z (176/15*t) with h|h
  · rw [← sub_neg,swap_arm_line ht (by unfold swapRoot at hl; linarith) h]
    exact mul_neg_of_pos_of_neg swap_slope_pos (sub_neg.mpr hl)
  rw [← sub_neg,split_arms,ord_zero ht (by linarith),zero_add]
  have h7 : swapTent 7 z (11/(11-1)*t) = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h11 : 0 < swapTent 11 z (7/(7-1)*t) := by
    refine lt_of_lt_of_le (lt_min ?_ ?_) (le_max_right _ _) <;> norm_num <;> linarith
  rw [flatDiff,h7,mul_zero,zero_sub]
  exact neg_neg_of_pos (mul_pos (by norm_num) h11)

theorem swap_arm_nonneg {z t : ℝ} (ht : 1 ≤ t) (hu : z ≤ swapRoot*t) :
    swapArm 11 7 z t ≤ swapArm 7 11 z t := by
  rcases lt_or_ge (19/2*t) z with h|h
  · rcases lt_or_eq_of_le hu with hx|hx
    · exact (swap_arm_before ht h hx).le
    subst z
    rw [← sub_nonneg,swap_arm_line ht (by unfold swapRoot; linarith)
      (by unfold swapRoot; linarith),sub_self,mul_zero]
  have h7 : swapTent 7 z t = 0 := by
    apply max_eq_left
    apply min_le_of_left_le
    norm_num
    linarith
  have h11 : swapTent 11 z t = 0 := by
    apply max_eq_left
    apply min_le_of_left_le
    norm_num
    linarith
  rw [← sub_nonneg,split_arms,flat_zero ht (by linarith)]
  simp [ordDiff,h7,h11]

end FareyProfile
#print axioms FareyProfile.swap_root_bounds
#print axioms FareyProfile.swap_slope_pos
#print axioms FareyProfile.swap_arm_before
#print axioms FareyProfile.swap_arm_line
#print axioms FareyProfile.swap_arm_after
#print axioms FareyProfile.swap_arm_nonneg
