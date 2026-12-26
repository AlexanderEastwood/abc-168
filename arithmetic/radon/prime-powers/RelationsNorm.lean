import Relations

/-! The coefficient projection is orthogonal. It selects a unique
representative of minimum sum of squared coefficients for each kernel. -/
noncomputable section
namespace PPR
open Matrix Finset
open scoped Kronecker

private theorem lag_transpose (p r s k : ℕ) :
    (L p r s k)ᵀ = L p r s k := by
  ext i j
  simp only [L,transpose_apply,kroneckerMap_apply,Matrix.one_apply]
  rw [avg_sym k j.2 i.2]
  simp only [Dig, eq_comm (a:=j.1) (b:=i.1)]

private theorem both_transpose (p r s k j : ℕ) :
    (D p r s k * L p r s j)ᵀ = D p r s k * L p r s j := by
  rw [DL]
  ext a b
  simp only [transpose_apply,kroneckerMap_apply]
  rw [avg_sym k b.1 a.1, avg_sym j b.2 a.2]

theorem projection_transpose (p r s : ℕ) :
    (projection p r s)ᵀ = projection p r s := by
  unfold projection
  rw [Matrix.transpose_add,lag_transpose,Matrix.transpose_sum]
  congr 1
  apply Finset.sum_congr rfl
  intro i _
  rw [mul_sub,Matrix.transpose_sub,both_transpose,both_transpose]

variable {p r s : ℕ}

theorem projection_adjoint (a b : Key p r s → ℝ) :
    (projection p r s *ᵥ a) ⬝ᵥ b = a ⬝ᵥ (projection p r s *ᵥ b) := by
  rw [Matrix.dotProduct_mulVec,← Matrix.mulVec_transpose,projection_transpose]

variable [NeZero p]

/-- Orthogonality to all vanishing linear combinations of lag kernels. -/
theorem projection_orthogonal (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s)
    (a b : Key p r s → ℝ) (h : (rows p r s)ᵀ *ᵥ b = 0) :
    (projection p r s *ᵥ a) ⬝ᵥ b = 0 := by
  rw [projection_adjoint,(relation_test hp ho hs b).mp h,dotProduct_zero]

/-- Exact sum of squares decomposition within one class of coefficient vectors. -/
theorem projection_pythagoras (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s)
    (a b : Key p r s → ℝ) (h : (rows p r s)ᵀ *ᵥ b = (rows p r s)ᵀ *ᵥ a) :
    b ⬝ᵥ b = (projection p r s *ᵥ a) ⬝ᵥ (projection p r s *ᵥ a) +
      (b - projection p r s *ᵥ a) ⬝ᵥ (b - projection p r s *ᵥ a) := by
  let c := projection p r s *ᵥ a
  have hz : (rows p r s)ᵀ *ᵥ (b-c) = 0 := by
    dsimp [c]
    rw [Matrix.mulVec_sub, projection_preserves hp ho hs, h, sub_self]
  have hc : c ⬝ᵥ (b-c) = 0 := projection_orthogonal hp ho hs a (b-c) hz
  have hd : (b-c) ⬝ᵥ c = 0 := (dotProduct_comm _ _).trans hc
  calc
    b ⬝ᵥ b = (c+(b-c)) ⬝ᵥ (c+(b-c)) := by rw [add_sub_cancel]
    _ = c ⬝ᵥ c + (b-c) ⬝ᵥ (b-c) := by
      rw [add_dotProduct,dotProduct_add,dotProduct_add,hc,hd,add_zero,zero_add]

/-- Among all representations of the same kernel, the projected coefficient
vector uniquely minimizes the Euclidean sum of squares. -/
theorem projection_minimal (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s)
    (a b : Key p r s → ℝ) (h : (rows p r s)ᵀ *ᵥ b = (rows p r s)ᵀ *ᵥ a) :
    (projection p r s *ᵥ a) ⬝ᵥ (projection p r s *ᵥ a) ≤ b ⬝ᵥ b ∧
    (b ⬝ᵥ b = (projection p r s *ᵥ a) ⬝ᵥ (projection p r s *ᵥ a) ↔
      b = projection p r s *ᵥ a) := by
  rw [projection_pythagoras hp ho hs a b h]
  constructor
  · apply le_add_of_nonneg_right
    unfold dotProduct
    exact Finset.sum_nonneg fun _ _ => mul_self_nonneg _
  · rw [add_eq_left, dotProduct_self_eq_zero, sub_eq_zero]

end PPR
