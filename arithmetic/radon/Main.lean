import Scaling
import Binary
import Distinct

/-!
A decoder specifies, for each primitive normal, a vector of coefficients
that may depend on that normal and cannot depend on the image.
-/
namespace Radon343

def OriginalFits {X : Type} (image : X → I) (n : ℕ) : Prop :=
  ∃ F : Fin n → X → ℝ, ∀ v : G, primitiveNormal v → ∃ a : Fin n → ℝ,
    ∀ x : X, originalEnergy v (image x) = ∑ j, a j * F j x

theorem reindex {X : Type} (image : X → I) (n : ℕ) :
    OriginalFits image n ↔
    ∃ F : Fin n → X → ℝ, ∀ i : Key, ∃ a : Fin n → ℝ,
      ∀ x : X, energy i (image x) = ∑ j, a j * F j x := by
  constructor
  · rintro ⟨F,hF⟩
    refine ⟨F,fun i => ?_⟩
    have h : energy i ∈ Set.range energy := ⟨i,rfl⟩
    rw [range_eq_original] at h
    obtain ⟨v,hv,e⟩ := h
    rw [← e]
    exact hF v hv
  · rintro ⟨F,hF⟩
    refine ⟨F,fun v hv => ?_⟩
    have h : originalEnergy v ∈ Set.range energy := by
      rw [range_eq_original]
      exact ⟨v,hv,rfl⟩
    obtain ⟨i,e⟩ := h
    rw [← e]
    exact hF i

/-- Minimum for every real 343 by 343 periodic image. -/
theorem real_minimum : IsLeast {n | OriginalFits (id : I → I) n} 7560 := by
  have h : {n | OriginalFits (id : I → I) n} = {n | Fits n} :=
    Set.ext fun n => reindex id n
  rw [h]
  exact optimal

/-- The same lower bound and attainment even for binary inputs. -/
theorem binary_minimum : IsLeast {n | OriginalFits (fun x : Binary => x.val) n} 7560 := by
  have h : {n | OriginalFits (fun x : Binary => x.val) n} = {n | FitsBinary n} :=
    Set.ext fun n => reindex _ n
  rw [h]
  exact binary_optimal

#print Radon343.Z
#print Radon343.G
#print Radon343.I
#print Radon343.δ
#print Radon343.Binary
#print Radon343.OriginalFits
#print Radon343.originalEnergy
#print Radon343.originalBin
#print Radon343.primitiveNormal
#check card_queries
#check range_eq_queries
#check different_count
#check restore
#check exact_rank
#check exact_nullity
#check real_minimum
#check binary_minimum
#print axioms energy_contrast
#print axioms restore
#print axioms independent
#print axioms real_minimum
#print axioms binary_minimum
end Radon343
