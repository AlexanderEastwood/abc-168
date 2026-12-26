import Rank

/-! A stronger lower bound. Only the one- and two-pixel probes are needed. -/
namespace Radon343

abbrev Binary := {x : I // ∀ z, x z = 0 ∨ x z = 1}

theorem recover_binary (k : I) (ev : ∀ z, k (-z) = k z)
    (h : ∀ x : Binary, liftK k x.val = 0) : k = 0 := by
  have h1 : ∀ z, spike 0 z = 0 ∨ spike 0 z = 1 := by
    intro z
    unfold spike
    split <;> simp
  have h0 := h ⟨spike 0,h1⟩
  simp only [liftK, LinearMap.coe_mk, AddHom.coe_mk] at h0
  simp [spike, ite_mul, mul_ite] at h0
  funext a
  by_cases ha : a = 0
  · subst a
    exact h0
  have h2 : ∀ z, (spike a + spike 0) z = 0 ∨ (spike a + spike 0) z = 1 := by
    intro z
    by_cases hz : z = a
    · subst z
      simp [spike,ha]
    by_cases h0z : z = 0
    · subst z
      simp [spike,Ne.symm ha]
    · simp [spike,hz,h0z]
  have hu := h ⟨spike a + spike 0,h2⟩
  simp only [liftK, LinearMap.coe_mk, AddHom.coe_mk, Pi.add_apply] at hu
  simp [spike, add_mul, mul_add, Finset.sum_add_distrib, ite_mul, mul_ite, ev, h0] at hu
  simp only [Pi.zero_apply]
  linarith

def binaryEnergy (i : Key) (x : Binary) := energy i x.val
def binaryRetained (i : Kept) := binaryEnergy i.val

theorem binary_independent : LinearIndependent ℝ binaryRetained := by
  rw [Fintype.linearIndependent_iff]
  intro g hg
  apply (Fintype.linearIndependent_iff.mp independent g)
  let k : I := ∑ i : Kept, g i • row i.val
  have ev : ∀ z, k (-z) = k z := by
    intro z
    simp only [k, Finset.sum_apply, Pi.smul_apply, row_even]
  have he : liftK k = ∑ i, g i • retained i := by
    simp only [k, map_sum, map_smul, ← expansion, retained]
  have eq : k = 0 := by
    apply recover_binary k ev
    intro x
    rw [he]
    simpa only [Finset.sum_apply, Pi.smul_apply, binaryRetained, binaryEnergy,
      retained, Pi.zero_apply] using congrFun hg x
  rw [← he,eq,map_zero]

def FitsBinary (n : ℕ) : Prop :=
  ∃ F : Fin n → Binary → ℝ, ∀ i : Key, ∃ a : Fin n → ℝ,
    ∀ x : Binary, binaryEnergy i x = ∑ k, a k * F k x

theorem binary_optimal : IsLeast {n : ℕ | FitsBinary n} 7560 := by
  constructor
  · obtain ⟨F,h⟩ := optimal.1
    refine ⟨fun k x => F k x.val,fun i => ?_⟩
    obtain ⟨a,ha⟩ := h i
    exact ⟨a,fun x => ha x.val⟩
  · rintro n ⟨F,hn⟩
    have h : Submodule.span ℝ (Set.range binaryRetained) ≤
        Submodule.span ℝ (Set.range F) := by
      refine Submodule.span_le.mpr ?_
      rintro _ ⟨i,rfl⟩
      obtain ⟨a,ha⟩ := hn i.val
      rw [← Fintype.range_linearCombination]
      refine ⟨a,?_⟩
      funext x
      simpa only [Fintype.linearCombination_apply, Finset.sum_apply, Pi.smul_apply,
        smul_eq_mul, binaryRetained] using (ha x).symm
    have := Module.Finite.span_of_finite ℝ (Set.finite_range F)
    change 7560 ≤ n
    rw [← card_kept, ← finrank_span_eq_card binary_independent]
    apply (Submodule.finrank_mono h).trans
    simpa [Set.finrank] using (finrank_range_le_card (R := ℝ) F)

#print axioms binary_optimal
end Radon343
