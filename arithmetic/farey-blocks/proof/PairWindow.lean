import BlockFold

/-! Exact high-score identity and bounds for two-prime comparisons. -/
noncomputable section
namespace FareyProfile

def coreGap (z t : ℝ) := swapArm 7 11 z t - swapArm 11 7 z t

theorem high_tents {z t : ℝ} (ht : 1 ≤ t) (hl : 32/3*t ≤ z) :
    coreGap z t =
      max 0 ((176/15*t-z)/9680832) -
      max 0 (min (10*(z-133/12*t)/154608960) ((371/30*t-z)/154608960)) := by
  have a : swapTent 7 z t = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have b : swapTent 11 z t = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have c : swapTent 7 z (11/(11-1)*t) =
      max 0 (((19/2+7/(7-1))*(11/(11-1)*t)-z)/7) := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith)]
  rw [coreGap,swapArm,swapArm,a,b,c,mul_zero,mul_zero,zero_add,zero_add]
  unfold swapTent
  rw [← mul_assoc (1/(7^6-7^4) : ℝ) (1/(11+1)), ← mul_assoc (1/(11^6-11^4) : ℝ) (1/(7+1)),
    mul_max_of_nonneg _ _ (by norm_num),mul_max_of_nonneg _ _ (by norm_num),
    mul_zero,mul_zero,mul_min_of_nonneg _ _ (by norm_num)]
  congr 2
  · ring
  · congr 1 <;> ring

theorem core_single_bound {t : ℝ} (ht : 1 ≤ t) (hu : t ≤ 19/18) :
    coreGap 12 t ≤ max 0 (swapSlope*(swapRoot*t-12)) := by
  rw [high_tents ht (by linarith)]
  apply sub_le_iff_le_add.mpr
  refine max_le (add_nonneg (le_max_left _ _) (le_max_left _ _)) ?_
  have he : (176/15*t-12)/9680832 =
      swapSlope*(swapRoot*t-12)+(371/30*t-12)/154608960 := by
    unfold swapSlope swapRoot
    ring
  rw [he]
  exact add_le_add (le_max_right _ _)
    (le_trans (le_min (by linarith) le_rfl) (le_max_right _ _))

theorem core_double_bound {t : ℝ} (ht : 1 ≤ t) (hu : t ≤ 19/18*(37/36)) :
    coreGap 12 t ≤ 80/10^9 := by
  rw [high_tents ht (by linarith)]
  refine (sub_le_self _ (le_max_left _ _)).trans ?_
  exact max_le (by norm_num) (by linarith)

theorem core_unit_bound : coreGap 12 1 ≤ -(237/100)/10^9 := by
  rw [high_tents le_rfl (by norm_num)]
  norm_num

end FareyProfile
#print axioms FareyProfile.high_tents
#print axioms FareyProfile.core_single_bound
#print axioms FareyProfile.core_double_bound
#print axioms FareyProfile.core_unit_bound
