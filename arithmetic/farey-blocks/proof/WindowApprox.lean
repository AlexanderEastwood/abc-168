import WindowCrossing

/-! Uniform control of the kernel in a neighborhood of the exact crossing,
with a linear error valid even for unbounded scalar multipliers. -/
noncomputable section
namespace FareyProfile

private theorem tent7_bound {z : ℝ} (hu : z ≤ 293/25) (x : ℝ) :
    0 ≤ swapTent 7 z x ∧ swapTent 7 z x ≤ 1/5 := by
  refine ⟨le_max_left _ _,max_le (by norm_num) ?_⟩
  by_contra! h
  obtain ⟨h₁,h₂⟩ := lt_min_iff.mp h
  norm_num at h₁ h₂
  linarith

private theorem tent11_bound {z : ℝ} (hu : z ≤ 293/25) (x : ℝ) :
    0 ≤ swapTent 11 z x ∧ swapTent 11 z x ≤ 1/5 := by
  refine ⟨le_max_left _ _,max_le (by norm_num) ?_⟩
  by_contra! h
  obtain ⟨h₁,h₂⟩ := lt_min_iff.mp h
  norm_num at h₁ h₂
  linarith

theorem swap_arm_approx {z t : ℝ} (hl : 58/5 ≤ z) (hu : z ≤ 293/25) (ht : 1 ≤ t) :
    |swapArm 7 11 z t - swapArm 11 7 z t - swapSlope*(swapRoot-z)| ≤ (t-1)/10000 := by
  rcases le_or_gt t (103/100) with h|h
  · rw [swap_arm_line ht (by linarith) (by linarith),abs_le]
    unfold swapSlope swapRoot
    constructor <;> linarith
  have h1 := tent7_bound hu t
  have h2 := tent7_bound hu (11/(11-1)*t)
  have h3 := tent11_bound hu t
  have h4 := tent11_bound hu (7/(7-1)*t)
  rw [abs_le]
  unfold swapArm swapSlope swapRoot
  norm_num at h2 h4 ⊢
  constructor <;> linarith

/-- Sufficient linear envelope for a negative average to the right of
the crossing. The constant term records the distance to the zero. -/
theorem swap_arm_upper {z t : ℝ} (hl : 58/5 ≤ z) (hu : z ≤ 293/25) (ht : 1 ≤ t) :
    swapArm 7 11 z t - swapArm 11 7 z t ≤
      (1/10000)*t-(1/10000+swapSlope*(z-swapRoot)) := by
  linarith only [(abs_le.mp (swap_arm_approx hl hu ht)).2]

theorem swap_arm_lower {z t : ℝ} (hl : 58/5 ≤ z) (hu : z ≤ 293/25) (ht : 1 ≤ t) :
    swapArm 11 7 z t - swapArm 7 11 z t ≤
      (1/10000)*t-(1/10000+swapSlope*(swapRoot-z)) := by
  linarith only [(abs_le.mp (swap_arm_approx hl hu ht)).1]

end FareyProfile
#print axioms FareyProfile.swap_arm_approx
#print axioms FareyProfile.swap_arm_upper
#print axioms FareyProfile.swap_arm_lower
