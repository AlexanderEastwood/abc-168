import TV

/-!
# Total variation after identifying the two global signs

Any finite state space Y equipped with a labeling Y ≃ X × Bool has two
sheets. For a law on Y, projecting to X amounts to averaging it with its
simultaneous sign reversal before measuring distance to a symmetric target.
The statement also applies to signed measures of arbitrary total mass.
-/

noncomputable section
namespace FareyMoment.Walk
open Finset

variable {X Y : Type*}

def flipBit (z : X × Bool) : X × Bool := (z.1,!z.2)

def symmetrize (σ : Y → Y) (a : Y → ℝ) (y : Y) : ℝ := (a y + a (σ y)) / 2

variable [Fintype X] [Fintype Y]

def flat (X : Type*) [Fintype X] (_ : X) : ℝ := (Fintype.card X : ℝ)⁻¹

theorem tv_reindex (e : Y ≃ X) (a b : X → ℝ) :
    tv (a ∘ e) (b ∘ e) = tv a b := by
  unfold tv
  rw [← Equiv.sum_comp e (fun x => |a x - b x|)]
  rfl

variable [DecidableEq X]

theorem pair_sum (e : Y ≃ X × Bool) (π : Y → X) (hπ : ∀ y, π y = (e y).1)
    (a : Y → ℝ) (x : X) :
    push π a x = a (e.symm (x,true)) + a (e.symm (x,false)) := by
  rw [push,← Equiv.sum_comp e.symm,Fintype.sum_prod_type]
  simp [hπ]

theorem push_flat (e : Y ≃ X × Bool) (π : Y → X) (hπ : ∀ y, π y = (e y).1) :
    push π (flat Y) = flat X := by
  funext x
  rw [pair_sum e π hπ]
  simp only [flat,Fintype.card_congr e,Fintype.card_prod,Fintype.card_bool,Nat.cast_mul,
    Nat.cast_ofNat,mul_inv]
  ring

private theorem sym_at (e : Y ≃ X × Bool) (π : Y → X) (σ : Y → Y)
    (hπ : ∀ y, π y = (e y).1) (hσ : ∀ y, e (σ y) = flipBit (e y))
    (a : Y → ℝ) (x : X) (b : Bool) :
    symmetrize σ a (e.symm (x,b)) = push π a x / 2 := by
  have hs : σ (e.symm (x,b)) = e.symm (x,!b) := by
    apply e.injective
    rw [hσ,e.apply_symm_apply,e.apply_symm_apply]
    rfl
  rw [symmetrize,hs,pair_sum e π hπ]
  cases b <;> simp [add_comm]

/-- The exact quotient distance for arbitrary measures on the oriented space. -/
theorem tv_orbits (e : Y ≃ X × Bool) (π : Y → X) (σ : Y → Y)
    (hπ : ∀ y, π y = (e y).1) (hσ : ∀ y, e (σ y) = flipBit (e y))
    (a b : Y → ℝ) :
    tv (push π a) (push π b) = tv (symmetrize σ a) (symmetrize σ b) := by
  rw [tv,tv,← Equiv.sum_comp e.symm,Fintype.sum_prod_type]
  congr 1
  apply Finset.sum_congr rfl
  intro x _
  simp only [Fintype.sum_bool,sym_at e π σ hπ hσ,← sub_div,abs_div,abs_of_pos
    (by norm_num : (0:ℝ) < 2)]
  ring

theorem tv_orbits_flat (e : Y ≃ X × Bool) (π : Y → X) (σ : Y → Y)
    (hπ : ∀ y, π y = (e y).1) (hσ : ∀ y, e (σ y) = flipBit (e y))
    (a : Y → ℝ) :
    tv (push π a) (flat X) = tv (symmetrize σ a) (flat Y) := by
  have hs : symmetrize σ (flat Y) = flat Y := by
    funext x
    simp only [symmetrize,flat]
    ring
  rw [← push_flat e π hπ,tv_orbits e π σ hπ hσ,hs]

theorem tv_orbits_le (e : Y ≃ X × Bool) (π : Y → X) (hπ : ∀ y, π y = (e y).1)
    (a : Y → ℝ) : tv (push π a) (flat X) ≤ tv a (flat Y) := by
  rw [← push_flat e π hπ]
  exact tv_push π a (flat Y)

theorem tv_orbits_invariant (e : Y ≃ X × Bool) (π : Y → X) (σ : Y → Y)
    (hπ : ∀ y, π y = (e y).1) (hσ : ∀ y, e (σ y) = flipBit (e y))
    (a : Y → ℝ) (ha : ∀ y, a (σ y) = a y) :
    tv (push π a) (flat X) = tv a (flat Y) := by
  have hs : symmetrize σ a = a := by
    funext x
    rw [symmetrize,ha]
    ring
  rw [tv_orbits_flat e π σ hπ hσ,hs]

theorem tv_bool (a : X × Bool → ℝ) :
    tv (push Prod.fst a) (flat X) = tv (symmetrize flipBit a) (flat (X × Bool)) :=
  tv_orbits_flat (Equiv.refl _) _ _ (fun _ => rfl) (fun _ => rfl) a

end FareyMoment.Walk

#print axioms FareyMoment.Walk.push_flat
#print axioms FareyMoment.Walk.tv_orbits
#print axioms FareyMoment.Walk.tv_orbits_flat
#print axioms FareyMoment.Walk.tv_bool

#print axioms FareyMoment.Walk.tv_orbits_le
#print axioms FareyMoment.Walk.tv_orbits_invariant
