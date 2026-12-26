import Rank

namespace Radon343

/-- A relation supported on at most two distinct indices cannot exist. -/
theorem different : Function.Injective energy := by
  intro i q h
  by_contra hi
  let c : Key → ℝ := fun j => (if j=i then 1 else 0) - (if j=q then 1 else 0)
  have rel : ∑ j, c j • energy j = 0 := by
    simp [c, sub_smul, ite_smul, Finset.sum_sub_distrib, h]
  have eq := (necessary rel).1
  rcases i with ⟨d,l,b,j⟩
  obtain ⟨k,hk,hq⟩ : ∃ k : Fin 7, k ≠ j ∧ k ≠ q.2.2.2 := by
    by_cases h0 : j = 0 ∨ q.2.2.2 = 0
    · by_cases h1 : j = 1 ∨ q.2.2.2 = 1
      · exact ⟨2,by omega,by omega⟩
      exact ⟨1,by omega,by omega⟩
    exact ⟨0,by omega,by omega⟩
  have hn : (d,l,b,k) ≠ q := fun e => hq (congrArg (fun p : Key => p.2.2.2) e)
  have hk' : (d,l,b,k) ≠ (d,l,b,j) := fun e => hk (congrArg (fun p : Key => p.2.2.2) e)
  have hu : c (d,l,b,k) = c (d,l,b,j) := (eq d l b k).trans (eq d l b j).symm
  simp only [c, ite_eq_right hk', ite_eq_right hn, ite_eq_right hi, ite_true] at hu
  norm_num at hu

theorem different_count : (Set.range energy).ncard = 8232 := by
  rw [Set.ncard_range_of_injective different]
  simp

#print axioms different_count
end Radon343
