import FareyCRT
import TensorCriterion
import Criterion

/-!
# Corrected spectrum of a coprime product

All spectra are multisets of real characteristic roots. The two factors
are greater than two. No additional restriction is imposed at the prime 2.
-/
noncomputable section
namespace FareyMoment
open Matrix
open scoped Kronecker Fin.CommRing
variable {l m : ℕ} [NeZero l] [NeZero m]

private def edge {n : ℕ} [NeZero n] (x : Fin n) : ℝ :=
  if x = 1 ∨ x = -1 then 1 else 0

private theorem bit_rule (hl : 2 < l) (hm : 2 < m) (x : Fin l) (y : Fin m) (b d : Bool) :
    (if (x=1 ∧ y=if b=d then 1 else -1) ∨ (x= -1 ∧ y= -(if b=d then 1 else -1))
      then (1:ℝ) else 0) =
    if b=d then (edge x * edge y + eps x * eps y)/2
    else (edge x * edge y - eps x * eps y)/2 := by
  have u := signs_differ hl
  have v := signs_differ hm
  by_cases e : b=d <;> by_cases a : x=1 <;> by_cases c : x= -1 <;>
    by_cases f : y=1 <;> by_cases g : y= -1 <;>
    norm_num [edge,eps,e,a,c,f,g,u,v,Ne.symm u,Ne.symm v] at *

theorem reindex_product (hl : 2 < l) (hm : 2 < m) (c : l.Coprime m) :
    reindex (vertexCRT hl hm c) (vertexCRT hl hm c) (realA (l*m)) =
      liftBlock (realA l ⊗ₖ realA m) (signedA l ⊗ₖ signedA m) := by
  ext x y
  simp only [reindex_apply,submatrix_apply,realA,of_apply,adjacent_vertexCRT hl hm c,
    liftBlock,kroneckerMap_apply,signedA]
  simp only [adjacent_iff]
  exact bit_rule hl hm (det x.1.1.val y.1.1.val) (det x.1.2.val y.1.2.val) x.2 y.2

theorem corrected_charpoly (hl : 2 < l) (hm : 2 < m) (c : l.Coprime m) :
    (realA (l*m)).charpoly = (realA l ⊗ₖ realA m).charpoly *
      (signedA l ⊗ₖ signedA m).charpoly := by
  rw [← charpoly_reindex (vertexCRT hl hm c),reindex_product hl hm c,block_charpoly]

theorem corrected_spectrum (hl : 2 < l) (hm : 2 < m) (c : l.Coprime m) :
    roots (l*m) = products (roots l) (roots m) + (signedA l ⊗ₖ signedA m).charpoly.roots := by
  rw [roots,← charpoly_reindex (vertexCRT hl hm c),reindex_product hl hm c]
  exact corrected_roots (realA_hermitian l) (realA_hermitian m) (signed_skew l) (signed_skew m)


/-- Product prescription written with multiplicities of the two extra values. -/
def prescription (l m : ℕ) [NeZero l] [NeZero m] : Multiset ℝ :=
  products (roots l) (roots m) +
    (Multiset.replicate (Fintype.card (Vertex (l*m)) / 4) (Real.sqrt ((l:ℝ)*m)) +
     Multiset.replicate (Fintype.card (Vertex (l*m)) / 4) (-Real.sqrt ((l:ℝ)*m)))

/-- Exact scope of the two-extra-values formula for coprime factors above 2. -/
theorem prescription_iff (hl : 2 < l) (hm : 2 < m) (c : l.Coprime m) :
    roots (l*m) = prescription l m ↔ (l.Prime ∨ l = 4) ∧ (m.Prime ∨ m = 4) := by
  have hcard : Fintype.card (Vertex (l*m)) / 4 = Fintype.card (Vertex l × Vertex m) / 2 := by
    rw [vertex_card_mul hl hm c,Fintype.card_prod]
    omega
  rw [corrected_spectrum hl hm c,prescription,hcard,add_right_inj,
    tensor_criterion hl hm (row_diag hl) (row_diag hm),signed_criterion hl,signed_criterion hm]

theorem level24_fails : roots 24 ≠ prescription 8 3 := by
  exact mt (prescription_iff (l:=8) (m:=3) (by decide) (by decide) (by decide)).mp (by decide)

theorem level45_fails : roots 45 ≠ prescription 9 5 := by
  exact mt (prescription_iff (l:=9) (m:=5) (by decide) (by decide) (by decide)).mp (by decide)

theorem level12_holds : roots 12 = prescription 4 3 := by
  exact (prescription_iff (l:=4) (m:=3) (by decide) (by decide) (by decide)).mpr (by decide)

theorem printed_case24 : prescription 8 3 = proposed := by
  unfold prescription proposed
  rw [vertex_card,show (verts (8*3)).length=192 from count_full,← add_assoc]
  norm_num

end FareyMoment
#print axioms FareyMoment.corrected_charpoly
#print axioms FareyMoment.corrected_spectrum
#print axioms FareyMoment.prescription_iff
#print axioms FareyMoment.level24_fails
#print axioms FareyMoment.printed_case24
#print axioms FareyMoment.level45_fails
#print axioms FareyMoment.level12_holds
