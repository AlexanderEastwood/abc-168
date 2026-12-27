import FourDef

/-!
Count the oriented four-letter words by splitting off their first digit.
The two final fibers are disjoint before the single common sign is forgotten.
-/

noncomputable section
namespace FareyProfile

open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset
open scoped Fin.CommRing

variable {n : ℕ} [NeZero n]

private theorem front (b : Fin n) (w : Fin 3 → Fin n) :
    (run (initial n) (Fin.cons (α := fun _ => Fin n) b w)).u =
      (b * (run (initial n) w).u.1 - (run (initial n) w).u.2,
        (run (initial n) w).u.1) := by
  rw [three_word]
  change (w 2 * (w 1 * (w 0 * (b * 1 + 0) + -1) + -(b * 1 + 0)) +
      -(w 0 * (b * 1 + 0) + -1),
    w 2 * (w 1 * (w 0 * (b * 0 + 1) + -0) + -(b * 0 + 1)) +
      -(w 0 * (b * 0 + 1) + -0)) = _
  apply Prod.ext <;> dsimp <;> ring

private theorem front_iff (b : Fin n) (w : Fin 3 → Fin n) (z : Primitive n) :
    (run (initial n) (Fin.cons (α := fun _ => Fin n) b w)).u = z.val ↔
    (run (initial n) w).u = (z.val.2, b*z.val.2-z.val.1) := by
  rw [front, Prod.ext_iff, Prod.ext_iff]
  dsimp
  constructor
  · rintro ⟨h,h'⟩
    rw [h'] at h
    exact ⟨h',by rw [← h, sub_sub_cancel]⟩
  · rintro ⟨h,h'⟩
    rw [h,h',sub_sub_cancel]
    exact ⟨rfl,rfl⟩

theorem four_count (z : Primitive n) :
    fourCount z = (univ.filter fun w : Fin 4 → Fin n => (run (initial n) w).u = z.val).card := by
  simp only [fourCount, orientedCount, OrientedWords, Fintype.card_subtype, card_filter]
  let e := Fin.consEquiv (n := 3) (fun _ => Fin n)
  rw [← Equiv.sum_comp e, Fintype.sum_prod_type]
  apply sum_congr rfl
  intro b _
  apply sum_congr rfl
  intro w _
  have h : (run (initial n) (e (b,w))).u = z.val ↔
      (run (initial n) w).u = (z.val.2,b*z.val.2-z.val.1) := front_iff b w z
  simp only [h]

def fourColumn (w : Fin 4 → Fin n) : Primitive n :=
  let f := run (initial n) w
  ⟨f.u, f.v, f.unitDet⟩

theorem four_count_sum (n : ℕ) [NeZero n] :
    ∑ z : Primitive n, fourCount z = n^4 := by
  have aux (z : Primitive n) : fourCount z =
      ∑ w : Fin 4 → Fin n, if fourColumn w = z then 1 else 0 := by
    rw [four_count, card_filter]
    apply sum_congr rfl
    intro w _
    have e : (run (initial n) w).u = z.val ↔ fourColumn w = z :=
      ⟨fun h => Subtype.ext h, fun h => congrArg Subtype.val h⟩
    simp only [e]
  simp_rw [aux]
  rw [sum_comm]
  simp

theorem four_sum (n : ℕ) [NeZero n] :
    ∑ z : Primitive n, fourMass z = 1 := by
  rw [show (∑ z : Primitive n, fourMass z) = _ from
    (sum_div univ (fun z : Primitive n => (fourCount z:ℝ)) ((n:ℝ)^4)).symm]
  rw [← Nat.cast_sum, four_count_sum, Nat.cast_pow, div_self (pow_ne_zero 4 (by exact_mod_cast NeZero.ne n))]

private theorem vertex_iff (f : Frame n) (y : Vertex n) :
    f.vertex = y ↔ f.u = y.val ∨ f.u = -y.val := by
  constructor
  · intro h
    have he : rep f.u = y.val := congrArg Subtype.val h
    unfold rep at he
    split at he
    · exact Or.inl he
    · exact Or.inr (neg_eq_iff_eq_neg.mp he)
  · intro h
    apply unique_sign
    change rep f.u = y.val ∨ rep f.u = -y.val
    unfold rep
    split
    · exact h
    · rcases h with h|h <;> simp [h]

theorem four_kernel (hn : 2 < n) (y : Vertex n) :
    (A n ^ 4) (base n) y =
      fourCount (signedVertex (y,true)) + fourCount (signedVertex (y,false)) := by
  rw [← initial_vertex, ← word_count hn, four_count, four_count]
  have h (w : Fin 4 → Fin n) :
      endpoint (initial n) w = y ↔
      (run (initial n) w).u = y.val ∨ (run (initial n) w).u = -y.val :=
    vertex_iff _ _
  simp only [h]
  rw [Finset.filter_or, Finset.card_union_of_disjoint]
  · rfl
  · exact Finset.disjoint_filter.mpr fun _ _ ha hb => vertex_not_fixed hn y (ha.symm.trans hb)

theorem transition_four (hn : 2 < n) (y : Vertex n) :
    (step n ^ 4) (base n) y =
      fourMass (signedVertex (y,true)) + fourMass (signedVertex (y,false)) := by
  rw [step,smul_pow,Matrix.smul_apply,smul_eq_mul,inv_pow,
    real_power,four_kernel hn,Nat.cast_add]
  unfold fourMass
  ring

end FareyProfile
#print axioms FareyProfile.four_count
#print axioms FareyProfile.four_sum
#print axioms FareyProfile.transition_four
