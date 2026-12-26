import Block
import Scalar
import Signed

/-!
A scalar square on the odd sector is equivalent to orthogonality of
both signed factors. The diagonal Gram entries fix the two scales,
so there is no ambiguity from reciprocal rescaling.
-/

noncomputable section
namespace FareyMoment
open Matrix
open scoped Kronecker

private theorem tensor_scalar {I J : Type*} [DecidableEq I] [DecidableEq J]
    {A : Matrix I I ℝ} {B : Matrix J J ℝ} {a b : ℝ} (ha : a ≠ 0) (hb : b ≠ 0)
    (x : I) (y : J) (hx : A x x = a) (hy : B y y = b) :
    A ⊗ₖ B = (a*b) • (1 : Matrix (I × J) (I × J) ℝ) ↔
      A = a • (1 : Matrix I I ℝ) ∧ B = b • (1 : Matrix J J ℝ) := by
  have e : (a*b) • (1 : Matrix (I × J) (I × J) ℝ) =
      (a • (1 : Matrix I I ℝ)) ⊗ₖ (b • (1 : Matrix J J ℝ)) := by
    rw [smul_kronecker,kronecker_smul,smul_smul,one_kronecker_one]
  rw [e]
  constructor
  · intro h
    constructor
    · ext i j
      have t := congrFun (congrFun h (i,y)) (j,y)
      apply mul_right_cancel₀ hb
      simpa only [kroneckerMap_apply,hy,Matrix.smul_apply,smul_eq_mul,Matrix.one_apply_eq,
        mul_one] using t
    · ext i j
      have t := congrFun (congrFun h (x,i)) (x,j)
      apply mul_left_cancel₀ ha
      simpa only [kroneckerMap_apply,hx,Matrix.smul_apply,smul_eq_mul,Matrix.one_apply_eq,
        mul_one] using t
  · rintro ⟨rfl,rfl⟩
    rfl

private theorem skew_tensor_square {I J : Type*} [Fintype I] [Fintype J]
    [DecidableEq I] [DecidableEq J] {A : Matrix I I ℝ} {B : Matrix J J ℝ}
    (ha : Aᵀ = -A) (hb : Bᵀ = -B) :
    (A ⊗ₖ B)^2 = (A * Aᵀ) ⊗ₖ (B * Bᵀ) := by
  rw [pow_two,← mul_kronecker_mul,ha,hb,Matrix.mul_neg,Matrix.mul_neg]
  ext i j
  simp only [kroneckerMap_apply,Matrix.neg_apply,neg_mul_neg]

theorem tensor_criterion {l m : ℕ} [NeZero l] [NeZero m] (hl : 2 < l) (hm : 2 < m)
    (dl : ∀ v : Vertex l, (signedA l * (signedA l)ᵀ) v v = (l:ℝ))
    (dm : ∀ v : Vertex m, (signedA m * (signedA m)ᵀ) v v = (m:ℝ)) :
    (signedA l ⊗ₖ signedA m).charpoly.roots =
      Multiset.replicate (Fintype.card (Vertex l × Vertex m) / 2) (Real.sqrt ((l:ℝ)*m)) +
      Multiset.replicate (Fintype.card (Vertex l × Vertex m) / 2) (-Real.sqrt ((l:ℝ)*m)) ↔
      signedA l * (signedA l)ᵀ = (l:ℝ) • (1 : Matrix (Vertex l) (Vertex l) ℝ) ∧
      signedA m * (signedA m)ᵀ = (m:ℝ) • (1 : Matrix (Vertex m) (Vertex m) ℝ) := by
  have a : (0:ℝ) < l := by exact_mod_cast (show 0 < l by omega)
  have b : (0:ℝ) < m := by exact_mod_cast (show 0 < m by omega)
  have hz : (signedA l ⊗ₖ signedA m).trace = 0 := by
    simp [Matrix.trace,Matrix.diag_apply,kroneckerMap_apply,signed_diag]
  rw [scalar_criterion (skew_tensor_hermitian (signed_skew l) (signed_skew m)) hz
    (mul_pos a b),skew_tensor_square (signed_skew l) (signed_skew m)]
  exact tensor_scalar a.ne' b.ne' (base l) (base m) (dl _) (dm _)

end FareyMoment

#print axioms FareyMoment.tensor_criterion
