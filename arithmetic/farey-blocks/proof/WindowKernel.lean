import Mathlib

/-!
Two exact rational windows for swapping the exponents 6 and 7 on the
primes 7 and 11. These are pointwise estimates for the scalar kernel.
Taking expectations requires a separate bound on the nonunit multiplier.
-/
noncomputable section
namespace FareyProfile

def swapTent (p z t : ℝ) :=
  max 0 (min ((1-1/p)*(z-(19/2)*t)) (((19/2+p/(p-1))*t-z)/p))

def swapArm (p q z t : ℝ) :=
  (1/(p^6-p^4))*(q*(q-3)/(q^2-1) * swapTent p z t +
    1/(q+1) * swapTent p z (q/(q-1)*t))

/-- In the upper window the 7-arm vanishes at t=1. Bound both its
ordinary and its nonunit tent from above by slopes through that point. -/
theorem swap_arm_neg_sharp {z t : ℝ} (hl : 296/25 ≤ z) (hu : z ≤ 593/50)
    (ht : 1 ≤ t) :
    swapArm 7 11 z t - swapArm 11 7 z t ≤ (1/150000)*(t-1) - 1/320000000 := by
  have h7 : swapTent 7 z t ≤ (4/5)*(t-1) := by
    apply max_le (by linarith)
    by_contra! h
    obtain ⟨h₁,h₂⟩ := lt_min_iff.mp h
    norm_num at h₁ h₂
    linarith
  have h7' : swapTent 7 z (11/(11-1)*t) ≤ (8/5)*(t-1) := by
    apply max_le (by linarith)
    by_contra! h
    obtain ⟨h₁,h₂⟩ := lt_min_iff.mp h
    norm_num at h₁ h₂
    linarith
  have h11 : 0 ≤ swapTent 11 z t := le_max_left _ _
  have h11' : 9/200 - 7/10*(t-1) ≤ swapTent 11 z (7/(7-1)*t) := by
    rcases le_total (9/200 - 7/10*(t-1)) 0 with h|h
    · exact h.trans (le_max_left _ _)
    refine le_trans (le_min ?_ ?_) (le_max_right _ _) <;> norm_num <;> linarith
  unfold swapArm
  norm_num at h7' h11' ⊢
  linarith only [ht,h7,h7',h11,h11']

theorem swap_arm_neg {z t : ℝ} (hl : 296/25 ≤ z) (hu : z ≤ 593/50) (ht : 1 ≤ t) :
    swapArm 7 11 z t - swapArm 11 7 z t ≤ (1/50000)*(t-1) - 1/400000000 := by
  linarith only [ht,swap_arm_neg_sharp hl hu ht]

/-- In the lower window both nonunit terms vanish, and the ordinary
terms share one positive part. This identity also holds below 19/2. -/
theorem swap_arm_initial {z t : ℝ} (hu : z ≤ 48/5) (ht : 1 ≤ t) :
    swapArm 7 11 z t - swapArm 11 7 z t =
      (10041121/1948884593040)*max 0 (z-19/2*t) := by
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
  have h₁ : swapTent 7 z t = max 0 ((1-1/7)*(z-19/2*t)) := by
    unfold swapTent
    rw [min_eq_left (by norm_num; linarith)]
  have h₂ : swapTent 11 z t = max 0 ((1-1/11)*(z-19/2*t)) := by
    unfold swapTent
    rw [min_eq_left (by norm_num; linarith)]
  unfold swapArm
  rw [h7,h11,h₁,h₂]
  rcases le_total 0 (z-19/2*t) with h|h
  · rw [max_eq_right (mul_nonneg (by norm_num : (0:ℝ) ≤ 1-1/7) h),
      max_eq_right (mul_nonneg (by norm_num : (0:ℝ) ≤ 1-1/11) h),max_eq_right h]
    ring
  · rw [max_eq_left (mul_nonpos_of_nonneg_of_nonpos (by norm_num : (0:ℝ) ≤ 1-1/7) h),
      max_eq_left (mul_nonpos_of_nonneg_of_nonpos (by norm_num : (0:ℝ) ≤ 1-1/11) h),
      max_eq_left h]
    ring

theorem swap_arm_pos {z t : ℝ} (hl : 477/50 ≤ z) (hu : z ≤ 48/5) (ht : 1 ≤ t) :
    1/5000000 - (1/20000)*(t-1) ≤ swapArm 7 11 z t - swapArm 11 7 z t := by
  rw [swap_arm_initial hu ht]
  linarith only [ht,hl, le_max_right (0:ℝ) (z-19/2*t)]

end FareyProfile
#print axioms FareyProfile.swap_arm_neg_sharp
#print axioms FareyProfile.swap_arm_neg
#print axioms FareyProfile.swap_arm_initial
#print axioms FareyProfile.swap_arm_pos
