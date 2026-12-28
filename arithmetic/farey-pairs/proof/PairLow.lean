import WindowKernel

/-! In the lower part of the common score band both shifted tents
vanish. The left unshifted tent has a useful linear lower bound. -/
noncomputable section
namespace FareyProfile.Vary

theorem low {z : ℝ} (hz : z ≤ 10) :
    0 ≤ swapArm 7 17 z 1 - swapArm 17 7 z 1 ∧
      (19/2 < z → 0 < swapArm 7 17 z 1 - swapArm 17 7 z 1) := by
  have hs : swapTent 7 z (17/(17-1)*1) = 0 := by
    apply max_eq_left
    apply min_le_of_left_le
    linarith
  have ht : swapTent 17 z (7/(7-1)*1) = 0 := by
    apply max_eq_left
    apply min_le_of_left_le
    linarith
  rw [swapArm,swapArm,hs,ht,mul_zero,mul_zero,add_zero,add_zero]
  by_cases hl : 19/2 < z
  · have h7 : (z-19/2)/6 ≤ swapTent 7 z 1 := by
      apply le_max_of_le_right
      apply le_min <;> linarith
    have h17 : swapTent 17 z 1 ≤ z-19/2 := by
      apply max_le (by linarith)
      apply min_le_of_left_le
      linarith
    constructor <;> intros <;> linarith only [hl,h7,h17]
  have h17 : swapTent 17 z 1 = 0 := by
    apply max_eq_left
    apply min_le_of_left_le
    linarith
  rw [h17]
  constructor
  · have h7 : 0 ≤ swapTent 7 z 1 := le_max_left _ _
    linarith only [h7]
  exact fun h => (hl h).elim

end FareyProfile.Vary
#print axioms FareyProfile.Vary.low
