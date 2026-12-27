import FourLocal
import FourLaw
import FourthTV
/-!
A sign-invariant event at a prime power. We count its complement by
translating two copies of the pairs of nonunits. They are disjoint
because 2 is a unit.
-/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk FareyMoment.Walk.Fourth Finset
open scoped Fin.CommRing
variable {n : ℕ} [NeZero n]

private def u (z : Primitive n) : Prop := IsUnit z.val.2
private def bad (z : Primitive n) : Prop := ¬ u z ∧ ¬ IsUnit (1-z.val.1)
private def good (z : Primitive n) : Prop := ¬ (bad z ∨ bad (primitiveNeg z))

private theorem neg_u (z : Primitive n) : u (primitiveNeg z) ↔ u z := by
  change IsUnit (-z.val.2) ↔ IsUnit z.val.2
  exact ⟨fun h => by simpa using h.neg, fun h => h.neg⟩

private theorem neg_good (z : Primitive n) : good (primitiveNeg z) ↔ good z := by
  unfold good
  rw [primitiveNeg_inv, or_comm]

private theorem sub_good (z : Primitive n) (h : u z) : good z := by
  rintro (hz|hz)
  · exact hz.1 h
  · exact hz.1 ((neg_u z).mpr h)

private def uEquiv (n : ℕ) [NeZero n] :
    {z : Primitive n // u z} ≃ Fin n × (Fin n)ˣ where
  toFun z := (z.val.val.1,(show IsUnit z.val.val.2 from z.property).unit)
  invFun y := ⟨⟨(y.1,y.2),(-↑(y.2⁻¹),0),by simp [det]⟩,y.2.isUnit⟩
  left_inv _ := Subtype.ext (Subtype.ext rfl)
  right_inv _ := Prod.ext rfl (Units.ext rfl)

private abbrev NonunitsFin (n : ℕ) [NeZero n] := {x : Fin n // ¬ IsUnit x}

private theorem nonunit_card (n : ℕ) [NeZero n] :
    Fintype.card (NonunitsFin n) = n - n.totient := by
  classical
  have e : {x : Fin n // IsUnit x} ≃ (Fin n)ˣ :=
    ⟨fun x => x.property.unit, fun u => ⟨u,u.isUnit⟩,
      fun _ => Subtype.ext rfl, fun _ => Units.ext rfl⟩
  rw [Fintype.card_subtype_compl, Fintype.card_congr e, unit_card, Fintype.card_fin]

private def badEquiv (n : ℕ) [NeZero n] [IsLocalRing (Fin n)] :
    {z : Primitive n // bad z} ≃ NonunitsFin n × NonunitsFin n where
  toFun z := (⟨1-z.val.val.1,z.property.2⟩,⟨z.val.val.2,z.property.1⟩)
  invFun y := by
    have hu : IsUnit (1 - y.1.val) :=
      (IsLocalRing.isUnit_or_isUnit_of_add_one (sub_add_cancel 1 y.1.val)).resolve_right y.1.property
    refine ⟨⟨(1 - y.1.val,y.2.val),(0,↑hu.unit⁻¹), by simp [det,hu.mul_val_inv]⟩,
      y.2.property,?_⟩
    change ¬ IsUnit (1 - (1 - y.1.val))
    rw [sub_sub_cancel]
    exact y.1.property
  left_inv _ := Subtype.ext (Subtype.ext (Prod.ext (sub_sub_cancel _ _) rfl))
  right_inv _ := Prod.ext (Subtype.ext (sub_sub_cancel _ _)) rfl

private theorem card_pos (n : ℕ) [NeZero n] :
    0 < (Fintype.card (Primitive n) : ℝ) := by
  have h : 0 < Fintype.card (Primitive n) :=
    Fintype.card_pos_iff.mpr ⟨⟨(1,0), (0,1), by simp [det]⟩⟩
  exact_mod_cast h

private theorem uniform_sum (n : ℕ) [NeZero n] :
    ∑ _z : Primitive n, uniformWeight n = 1 := by
  rw [sum_const,card_univ,nsmul_eq_mul,uniformWeight,one_div,mul_inv_cancel₀ (card_pos _).ne']

variable {p e : ℕ} [NeZero p]

private theorem disjoint_bad (hp : p.Prime) (he : 0 < e) (ho : 2 < p)
    (z : Primitive (p^e)) (h : bad z) : ¬ bad (primitiveNeg z) := by
  let := prime_power_local hp he
  have h2 : IsUnit ((1-z.val.1) + (1-(-z.val.1))) := by
    rw [show (1-z.val.1) + (1-(-z.val.1)) = ((2:ℕ):Fin (p^e)) by push_cast; ring]
    exact (prime_power_unit hp he 2).mpr (fun hd => ho.not_ge (Nat.le_of_dvd (by decide) hd))
  intro hz
  exact hz.2 ((IsLocalRing.isUnit_or_isUnit_of_isUnit_add h2).resolve_left h.2)

open scoped Classical

private theorem u_mass (hp : p.Prime) (he : 0 < e) :
    Fourth.mass (fun _ : Primitive (p^e) => uniformWeight (p^e)) u = 1/(1+1/(p:ℝ)) := by
  rw [Fourth.mass, ← sum_filter, sum_const, nsmul_eq_mul, ← Fintype.card_subtype,
    Fintype.card_congr (uEquiv _), Fintype.card_prod, Fintype.card_fin, unit_card,
    uniformWeight, ← mul_div_assoc, mul_one]
  have hpos : 0 < (p:ℝ) := by exact_mod_cast hp.pos
  rw [div_eq_div_iff (card_pos _).ne' (by positivity), primitive_card_real_four hp he,
    Nat.totient_prime_pow hp he, ← Nat.pow_pred_mul he]
  simp only [Nat.cast_mul, Nat.cast_sub hp.one_lt.le]
  push_cast
  field_simp
  ring

private theorem bad_mass (hp : p.Prime) (he : 0 < e) (ho : 2 < p) :
    2 * Fourth.mass (fun _ : Primitive (p^e) => uniformWeight (p^e)) bad = loss (1/(p:ℝ)) := by
  let := prime_power_local hp he
  have ht : p^e - (p^e).totient = p^(e-1) := by
    rw [Nat.totient_prime_pow hp he, Nat.mul_sub_left_distrib, Nat.pow_pred_mul he, mul_one,
      Nat.sub_sub_self (Nat.pow_le_pow_right hp.pos (by omega))]
  rw [Fourth.mass, ← sum_filter, sum_const, nsmul_eq_mul, ← Fintype.card_subtype,
    Fintype.card_congr (badEquiv _), Fintype.card_prod, nonunit_card, ht,
    uniformWeight, ← mul_div_assoc, mul_one, ← mul_div_assoc, loss]
  have hpos : 0 < (p:ℝ) := by exact_mod_cast hp.pos
  have hu : 1/(p:ℝ) ≤ 1/3 := one_div_le_one_div_of_le (by norm_num) (by exact_mod_cast ho)
  have hs : 0 < 1 - (1/(p:ℝ))^2 := by
    have h : 0 < 1/(p:ℝ) := by positivity
    nlinarith
  rw [div_eq_div_iff (card_pos _).ne' hs.ne', primitive_card_real_four hp he]
  push_cast
  field_simp

private theorem good_mass (hp : p.Prime) (he : 0 < e) (ho : 2 < p) :
    Fourth.mass (fun _ : Primitive (p^e) => uniformWeight (p^e)) good = 1-loss (1/(p:ℝ)) := by
  have h (z : Primitive (p^e)) : (if good z then uniformWeight (p^e) else 0) =
      uniformWeight (p^e) - ((if bad z then uniformWeight (p^e) else 0) +
      (if bad (primitiveNeg z) then uniformWeight (p^e) else 0)) := by
    by_cases hz : bad z
    · simp [good,hz,disjoint_bad hp he ho z hz]
    simp [good,hz]
    split <;> simp_all
  have hr : (∑ z : Primitive (p^e), if bad (primitiveNeg z) then uniformWeight (p^e) else 0) =
      Fourth.mass (fun _ : Primitive (p^e) => uniformWeight (p^e)) bad :=
    Equiv.sum_comp (orient false) (fun z : Primitive (p^e) =>
      if bad z then uniformWeight (p^e) else 0)
  rw [Fourth.mass]
  simp_rw [h]
  rw [sum_sub_distrib,sum_add_distrib,uniform_sum,hr,← bad_mass hp he ho,two_mul]
  rfl

theorem local_event (hp : p.Prime) (he : 0 < e) (ho : 2 < p) :
    tv (fourMass (n:=p^e)) (fun _ => uniformWeight (p^e)) ≤ (1/(p:ℝ))^2 ∧
    ∃ g : Primitive (p^e) → Prop, ∃ _dg : DecidablePred g,
      (∀ z, g (primitiveNeg z) ↔ g z) ∧
      Fourth.mass (fun _ => uniformWeight (p^e)) g = 1-loss (1/(p:ℝ)) ∧
      Fourth.mass fourMass g = 1-3*(1/(p:ℝ))^2+2*(1/(p:ℝ))^3 := by
  have hu : 1/(p:ℝ) ≤ 1/3 := one_div_le_one_div_of_le (by norm_num) (by exact_mod_cast ho)
  have hh := local_bounds (1/(p:ℝ)) (by positivity) hu fourMass (fun _ => uniformWeight (p^e))
    (four_sum (p^e)) (uniform_sum _) (fun _ => by unfold uniformWeight; positivity)
    u good sub_good (u_mass hp he) (good_mass hp he ho)
    (four_unit hp he) (four_lower hp he) (fun z hz hg => four_eq hp he z hz (by
      by_contra ha
      exact hg (Or.inl ⟨hz,ha⟩)))
  exact ⟨hh.1, good, inferInstance, neg_good, good_mass hp he ho, hh.2⟩

end FareyProfile
#print axioms FareyProfile.local_event
