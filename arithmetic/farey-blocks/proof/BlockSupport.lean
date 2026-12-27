import BlockKernel
import BlockApproach

/-! Support and continuity of the fixed block at unit scale. -/
noncomputable section
namespace FareyProfile

private theorem arm_low {p q : ℕ} (hp : 2 < p) (hq : 5 ≤ q) {z x y : ℝ}
    (hz : z ≤ 19/2) (hx : 1 ≤ x) (hy : 1 ≤ y) : wideArm p q z x y = 0 := by
  have h (a b : ℝ) (ha : 1 ≤ a) (hb : 1 ≤ b) : innerTent p z a b = 0 :=
    tent_low (by exact_mod_cast hp) (by linarith)
  have hw := (sparse_weights hq).2.2
  rw [wideArm,h x y hx hy,h _ _
    (one_le_mul_of_one_le_of_one_le hw hx) (one_le_mul_of_one_le_of_one_le hw hy),
    mul_zero,mul_zero,add_zero,mul_zero]

theorem block_zero {R : ℕ} [NeZero R] (hr : Odd R) {z : ℝ} (hz : z ≤ 19/2) :
    blockKernel R z 1 1 = 0 := by
  simp only [blockKernel,mul_one]
  refine (sign_congr hr (G := fun _ _ => 0) ?_).trans (by simp [signAvg,pairAvg])
  intro x y hx hy
  rw [swapKernel,arm_low (p:=7) (q:=11) (by decide) (by decide) hz hx hy,
    arm_low (p:=11) (q:=7) (by decide) (by decide) hz hx hy,sub_zero]

theorem block_nonneg {R : ℕ} [NeZero R] (hr : Odd R)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) {z : ℝ} (hz : z ≤ swapRoot) :
    0 ≤ blockKernel R z 1 1 := by
  simp only [blockKernel,mul_one]
  refine sign_nonneg hr (fun p h => by have := pr p h; omega) _
    (kernel_zero (hz.trans (by norm_num [swapRoot]))) ?_
  intro t ht
  rw [kernel_diag,sub_nonneg]
  exact swap_arm_nonneg ht (hz.trans (le_mul_of_one_le_right (by norm_num [swapRoot]) ht))

theorem block_line (R : ℕ) [NeZero R] : Continuous (fun z => blockKernel R z 1 1) := by
  have h : Continuous (fun x : ℝ => (x, (1:ℝ))) := by fun_prop
  have h' := (block_continuous R).comp h
  simpa only [Function.comp_def,Function.uncurry] using h'

end FareyProfile
#print axioms FareyProfile.block_zero
#print axioms FareyProfile.block_nonneg
#print axioms FareyProfile.block_line
