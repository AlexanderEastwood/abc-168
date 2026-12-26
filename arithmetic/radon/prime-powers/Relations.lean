import Projectors
import Layers
import Gram

/-!
An explicit test for every linear relation among the normalized kernels.
Directions and lag contrasts isolate the entire null space of the Gram matrix.
-/
noncomputable section
namespace PPR
open Matrix Finset

/-- Keep all lag means, then average each lag contrast over the directions
at its own level. -/
def projection (p r s : ℕ) : Square p r s :=
  L p r s 0 + ∑ k ∈ Icc 1 s, D p r s k * (L p r s k - L p r s (k-1))

variable {p r s : ℕ} [NeZero p]

theorem gram_projection (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s) :
    ProjectionLaws (rows p r s * (rows p r s)ᵀ) (projection p r s) := by
  have h := hp.pos
  have hg : rows p r s * (rows p r s)ᵀ = ∑ k ∈ Icc 1 s, part p r s k := by
    ext i j
    obtain ⟨e,he,hc,eq⟩ := gram_entry hp ho hs i j
    exact eq.trans (telescope ho i j he hc).symm
  exact projectors_support s (D p r s) (L p r s) (alpha p r s) (beta p r s) _ hs
    (fun _ hi _ hj => D_mul h (mem_Icc.mp hi).2 (mem_Icc.mp hj).2)
    (fun _ hi _ hj => L_mul h hi hj)
    (fun i _ j _ => commute_DL p r s i j) (D_top hs)
    (fun _ hk => alpha_pos ho _ _ (mem_Icc.mp hk).1)
    (fun k _ => beta_pos h r s k) hg

theorem projection_idempotent (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s) :
    projection p r s * projection p r s = projection p r s :=
  (gram_projection hp ho hs).idem

/-- Vanishing of the projected coefficients is necessary and sufficient.
This includes every dependence, even when the lag is divisible by the prime. -/
theorem relation_test (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s)
    (a : Key p r s → ℝ) :
    (rows p r s)ᵀ *ᵥ a = 0 ↔ projection p r s *ᵥ a = 0 := by
  have hg := Matrix.self_mul_conjTranspose_mulVec_eq_zero (rows p r s) a
  rw [Matrix.conjTranspose_eq_transpose_of_trivial] at hg
  exact hg.symm.trans ((gram_projection hp ho hs).kernel a)

/-- Two coefficient vectors give the same kernel exactly when their
projected representatives coincide. -/
theorem relation_eq (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s)
    (a b : Key p r s → ℝ) :
    (rows p r s)ᵀ *ᵥ a = (rows p r s)ᵀ *ᵥ b ↔
      projection p r s *ᵥ a = projection p r s *ᵥ b := by
  simpa only [Matrix.mulVec_sub,sub_eq_zero] using relation_test hp ho hs (a-b)

/-- Replacing any coefficient vector with its projection preserves the
linear combination of kernel rows. -/
theorem projection_preserves (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s)
    (a : Key p r s → ℝ) :
    (rows p r s)ᵀ *ᵥ (projection p r s *ᵥ a) = (rows p r s)ᵀ *ᵥ a := by
  rw [relation_eq hp ho hs, Matrix.mulVec_mulVec, projection_idempotent hp ho hs]

end PPR
