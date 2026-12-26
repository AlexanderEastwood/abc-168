import Fold
import Retained

/-!
The exact dimension and minimum for real images. The storage functions may
be nonlinear. Each decoded output must be one fixed linear combination.
-/
namespace Radon343
open Spatial Submodule

theorem retained_mem (i : Key) (h : ¬omitKey i) :
    energy i ∈ span ℝ (Set.range retained) :=
  subset_span ⟨⟨i,h⟩,rfl⟩

theorem attained (i : Key) : energy i ∈ span ℝ (Set.range retained) := by
  by_cases h : omitKey i
  · rcases i with ⟨d,l,b,j⟩
    obtain ⟨_,_,hj⟩ := h
    change j=6 at hj
    subst j
    let M := span ℝ (Set.range retained)
    rw [restore]
    apply M.sub_mem
    · apply M.sub_mem
      · apply M.add_mem <;> apply M.sum_mem <;> intros <;>
          apply retained_mem <;> simp [omitKey]
      · apply M.sum_mem
        intro j _
        apply retained_mem
        simp [omitKey]
    · apply M.sum_mem
      intro k hk
      exact retained_mem _ (fun hem => (Finset.mem_erase.mp hk).1 hem.2.2)
  · exact retained_mem i h

theorem exact_rank : Module.finrank ℝ (span ℝ (Set.range energy)) = 7560 := by
  have e : span ℝ (Set.range energy) = span ℝ (Set.range retained) := by
    apply le_antisymm
    · refine span_le.mpr ?_
      rintro _ ⟨i,rfl⟩
      exact attained i
    · refine span_le.mpr ?_
      rintro _ ⟨i,rfl⟩
      exact subset_span ⟨i.val,rfl⟩
  rw [e,retained_rank]

theorem exact_nullity :
    Module.finrank ℝ (LinearMap.ker (Fintype.linearCombination ℝ energy)) = 672 := by
  have e := (Fintype.linearCombination ℝ energy).finrank_range_add_finrank_ker
  rw [Fintype.range_linearCombination,exact_rank,Module.finrank_pi,card_all] at e
  omega

/-- n arbitrary measurements suffice when, for each output, there are
    n coefficients independent of the input image giving that output. -/
def Fits (n : ℕ) : Prop :=
  ∃ F : Fin n → I → ℝ, ∀ i : Key, ∃ a : Fin n → ℝ,
    ∀ x : I, energy i x = ∑ k, a k * F k x

theorem optimal : IsLeast {n : ℕ | Fits n} 7560 := by
  constructor
  · let e : Kept ≃ Fin 7560 := Fintype.equivFinOfCardEq card_kept
    let F : Fin 7560 → I → ℝ := fun j => retained (e.symm j)
    have hr : Set.range F = Set.range retained := by
      ext x
      constructor
      · rintro ⟨j,rfl⟩
        exact ⟨e.symm j,rfl⟩
      · rintro ⟨i,rfl⟩
        exact ⟨e i,by simp [F]⟩
    refine ⟨F,fun i => ?_⟩
    have h : energy i ∈ LinearMap.range (Fintype.linearCombination ℝ F) := by
      rw [Fintype.range_linearCombination,hr]
      exact attained i
    obtain ⟨a,ha⟩ := h
    refine ⟨a,fun x => ?_⟩
    simpa only [Fintype.linearCombination_apply, Finset.sum_apply, Pi.smul_apply, smul_eq_mul]
      using (congrFun ha x).symm
  · rintro n ⟨F,hF⟩
    apply minimum F
    intro i
    obtain ⟨a,ha⟩ := hF i
    rw [← Fintype.range_linearCombination]
    refine ⟨a,?_⟩
    funext x
    simpa only [Fintype.linearCombination_apply, Finset.sum_apply, Pi.smul_apply, smul_eq_mul]
      using (ha x).symm

#print axioms exact_rank
#print axioms exact_nullity
#print axioms optimal
end Radon343
