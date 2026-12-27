import FourLaw
import FourthTV

/-!
Projection by the single simultaneous sign. Any invariant witness event
retains its mass, while projection can only decrease total variation.
-/

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

variable {n : ℕ} [NeZero n]

private theorem symm_sum :
    ∑ z : Primitive n, symmetrize primitiveNeg fourMass z = 1 := by
  have h : (∑ z : Primitive n, fourMass (primitiveNeg z)) = 1 :=
    (Equiv.sum_comp (orient false) fourMass).trans (four_sum n)
  unfold symmetrize
  rw [← sum_div, sum_add_distrib, four_sum, h]
  norm_num

private theorem symm_mass (g : Primitive n → Prop) [DecidablePred g]
    (hg : ∀ z, g (primitiveNeg z) ↔ g z) :
    Fourth.mass (symmetrize primitiveNeg fourMass) g = Fourth.mass fourMass g := by
  have h : (∑ z, if g z then fourMass (primitiveNeg z) else 0) = Fourth.mass fourMass g := by
    unfold Fourth.mass
    refine Eq.trans ?_ (Equiv.sum_comp (orient false) (fun z => if g z then fourMass z else 0))
    apply sum_congr rfl
    intro z _
    change _ = if g (primitiveNeg z) then fourMass (primitiveNeg z) else 0
    simp only [hg]
  have e (z : Primitive n) :
      (if g z then symmetrize primitiveNeg fourMass z else 0) =
      ((if g z then fourMass z else 0) + (if g z then fourMass (primitiveNeg z) else 0)) / 2 := by
    by_cases h : g z <;> simp [h,symmetrize]
  unfold Fourth.mass at *
  simp_rw [e]
  rw [← sum_div, sum_add_distrib, h]
  ring

theorem four_projection (hn : 2 < n) {u v b : ℝ}
    (hi : tv (fourMass (n:=n)) (fun _ => uniformWeight n) ≤ b)
    (g : Primitive n → Prop) [DecidablePred g]
    (hg : ∀ z, g (primitiveNeg z) ↔ g z)
    (hu : Fourth.mass (fun _ => uniformWeight n) g = u)
    (hv : Fourth.mass fourMass g = v) :
    u - v ≤ tv (fun y => (step n ^ 4) (base n) y) (fun _ => 1/(Fintype.card (Vertex n):ℝ)) ∧
      tv (fun y => (step n ^ 4) (base n) y) (fun _ => 1/(Fintype.card (Vertex n):ℝ)) ≤ b := by
  let e := (vertexSheets hn).symm
  let π := fun z => (e z).1
  have hπ : ∀ z, π z = (e z).1 := fun _ => rfl
  have eq : (fun y => (step n ^ 4) (base n) y) = push π fourMass := by
    funext y
    rw [transition_four hn, pair_sum e π hπ]
    rfl
  have hσ (z : Primitive n) : e (primitiveNeg z) = flipBit (e z) := by
    apply e.symm.injective
    rw [Equiv.symm_apply_apply]
    apply Subtype.ext
    have h := vertexSheets_flip hn (e z)
    change _ = -((e.symm (e z)).val) at h
    rw [Equiv.symm_apply_apply] at h
    exact h.symm
  have hf : (fun _ : Primitive n => uniformWeight n) = flat (Primitive n) := by
    funext z
    simp [flat, uniformWeight]
  have hx : (fun _ : Vertex n => 1 / (Fintype.card (Vertex n):ℝ)) = flat (Vertex n) := by
    funext z
    simp [flat]
  rw [eq,hx]
  rw [hf] at hi hu
  refine ⟨?_, (tv_orbits_le e π hπ fourMass).trans hi⟩
  rw [tv_orbits_flat e π primitiveNeg hπ hσ]
  have hbase : ∑ z, flat (Primitive n) z = 1 := by
    have : Nonempty (Primitive n) := ⟨signedVertex (base n,true)⟩
    have hc : (Fintype.card (Primitive n):ℝ) ≠ 0 := by positivity
    simp [flat,hc]
  have h := Fourth.event_bound _ _ symm_sum hbase g
  rwa [symm_mass g hg,hu,hv] at h

end FareyProfile
#print axioms FareyProfile.four_projection
