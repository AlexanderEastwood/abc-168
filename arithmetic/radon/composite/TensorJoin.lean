import Mathlib

/-!
# Rank of a difference with a projected subspace in its range

The image of Z - A contains that of Z by assumption. It must then contain
that of A as well. A projection M onto the image of Z restricts to a
projection on the image of A, giving the intersection explicitly.
-/

namespace CR
open Matrix

variable {X Y : Type*} [Fintype Y] {A Z : Matrix X Y ℝ}

theorem range_sub_eq_sup (h : Z.mulVecLin.range ≤ (Z-A).mulVecLin.range) :
    (Z-A).mulVecLin.range = Z.mulVecLin.range ⊔ A.mulVecLin.range := by
  apply le_antisymm
  · rintro _ ⟨x,rfl⟩
    rw [Matrix.mulVecLin_apply,Matrix.sub_mulVec]
    exact Submodule.sub_mem _ (Submodule.mem_sup_left ⟨x,rfl⟩)
      (Submodule.mem_sup_right ⟨x,rfl⟩)
  · refine sup_le h ?_
    rintro _ ⟨x,rfl⟩
    have hz : Z *ᵥ x ∈ (Z-A).mulVecLin.range := h ⟨x,rfl⟩
    have hd : (Z-A) *ᵥ x ∈ (Z-A).mulVecLin.range := ⟨x,rfl⟩
    have ha := Submodule.sub_mem _ hz hd
    rw [Matrix.sub_mulVec,sub_sub_cancel] at ha
    exact ha

variable [Fintype X] {M : Matrix X X ℝ}

theorem range_mul_eq_inf (hm : M * M = M)
    (ha : (M*A).mulVecLin.range ≤ A.mulVecLin.range) :
    (M*A).mulVecLin.range = M.mulVecLin.range ⊓ A.mulVecLin.range := by
  apply le_antisymm
  · refine le_inf ?_ ha
    rw [Matrix.mulVecLin_mul]
    exact LinearMap.range_comp_le_range _ _
  · rintro v ⟨⟨u,hu⟩,⟨x,hx⟩⟩
    refine ⟨x,?_⟩
    change M *ᵥ u = v at hu
    change A *ᵥ x = v at hx
    rw [Matrix.mulVecLin_apply,← Matrix.mulVec_mulVec,hx,← hu,
      Matrix.mulVec_mulVec,hm]

theorem rank_join (hm : M * M = M)
    (hz : Z.mulVecLin.range = M.mulVecLin.range)
    (ha : (M*A).mulVecLin.range ≤ A.mulVecLin.range)
    (hj : M.mulVecLin.range ≤ (Z-A).mulVecLin.range) :
    (Z-A).rank + (M*A).rank = Z.rank + A.rank := by
  have hs := range_sub_eq_sup (A:=A) (Z:=Z) (hz.le.trans hj)
  have hi := range_mul_eq_inf hm ha
  rw [← hz] at hi
  have e := Submodule.finrank_sup_add_finrank_inf_eq Z.mulVecLin.range A.mulVecLin.range
  rw [← hs,← hi] at e
  exact e

end CR
