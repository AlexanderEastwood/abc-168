import Three

/-! Counts of primitive pairs and pairs with the second coordinate
congruent to -1 at a prime dividing the modulus. -/

namespace FareyMoment.Digits
open scoped Fin.CommRing

abbrev Primitive (n : ℕ) [NeZero n] := {x : Pair n // Unimod x}

noncomputable instance primitiveFintype (n : ℕ) [NeZero n] :
    Fintype (Primitive n) := by
  letI := Classical.decPred (@Unimod n _)
  exact Subtype.fintype _

variable {p e : ℕ} [NeZero p]

private abbrev Multiples (p e : ℕ) := {x : Fin (p^e) // p ∣ x.val}

omit [NeZero p] in
private def multipleEquiv (hp : p.Prime) (he : 0 < e) :
    Multiples p e ≃ Fin (p^(e-1)) :=
  have hn : p^(e-1) * p = p^e := by
    rw [← pow_succ, Nat.sub_add_cancel he]
  { toFun := fun x => ⟨x.val.val / p, by
      rw [Nat.div_lt_iff_lt_mul hp.pos, hn]
      exact x.val.isLt⟩
    invFun := fun i => ⟨⟨i.val * p, by
      simpa only [hn] using Nat.mul_lt_mul_of_pos_right i.isLt hp.pos⟩,
      dvd_mul_left p i.val⟩
    left_inv := fun x => Subtype.ext (Fin.ext (Nat.div_mul_cancel x.property))
    right_inv := fun i => Fin.ext (Nat.mul_div_cancel i.val hp.pos) }

private theorem unit_val (hp : p.Prime) (he : 0 < e) (x : Fin (p^e)) :
    IsUnit x ↔ ¬ p ∣ x.val := by
  simpa only [Fin.cast_val_eq_self] using prime_power_unit hp he x.val

private theorem bad_pair (hp : p.Prime) (he : 0 < e) (x : Pair (p^e)) :
    ¬ Unimod x ↔ p ∣ x.1.val ∧ p ∣ x.2.val := by
  let := prime_power_local hp he
  rw [← not_iff_not, not_not, not_and_or, ← unit_val hp he, ← unit_val hp he]
  constructor
  · rintro ⟨v,hv⟩
    have hx : x.1*v.2 + x.2*(-v.1) = 1 := by simpa [det, sub_eq_add_neg] using hv
    rcases IsLocalRing.isUnit_or_isUnit_of_add_one hx with h|h
    · exact Or.inl (isUnit_of_mul_isUnit_left h)
    · exact Or.inr (isUnit_of_mul_isUnit_left h)
  · rintro (u|u)
    · exact ⟨(0,↑u.unit⁻¹), by simp [det, u.mul_val_inv]⟩
    · exact ⟨(-↑u.unit⁻¹,0), by simp [det, u.mul_val_inv]⟩

theorem primitive_card (hp : p.Prime) (he : 0 < e) :
    Fintype.card (Primitive (p^e)) = (p^e)^2 - (p^(e-1))^2 := by
  classical
  have eqv : {x : Pair (p^e) // ¬ Unimod x} ≃ Pair (p^(e-1)) :=
    (Equiv.subtypeEquivRight (bad_pair hp he)).trans
      (Equiv.subtypeProdEquivProd.trans
        (Equiv.prodCongr (multipleEquiv hp he) (multipleEquiv hp he)))
  have h := Fintype.card_congr eqv
  rw [Fintype.card_subtype_compl] at h
  have ht := Fintype.card_subtype_le (@Unimod (p^e) _)
  have hs := Nat.sub_sub_self ht
  rw [h] at hs
  simpa only [Pair, Fintype.card_prod, Fintype.card_fin, sq] using hs.symm

private def markedEquiv (hp : p.Prime) (he : 0 < e) :
    {x : Primitive (p^e) // p ∣ x.val.2.val + 1} ≃ Fin (p^e) × Multiples p e :=
  have shift : ∀ d : Fin (p^e), p ∣ d.val + 1 ↔ p ∣ (d+1).val := by
    intro d
    rw [← not_iff_not, ← prime_power_unit hp he, ← unit_val hp he,
      Nat.cast_add, Nat.cast_one, Fin.cast_val_eq_self]
  { toFun := fun x => (x.val.val.1, ⟨x.val.val.2 + 1, (shift _).mp x.property⟩)
    invFun := fun x =>
      have hx : p ∣ (x.2.val - 1).val + 1 := (shift _).mpr (by
        rw [sub_add_cancel]
        exact x.2.property)
      ⟨⟨(x.1,x.2.val-1), by
        by_contra h
        have hd := ((bad_pair hp he _).mp h).2
        exact hp.not_dvd_one ((Nat.dvd_add_right hd).mp hx)⟩, hx⟩
    left_inv := fun x => Subtype.ext (Subtype.ext (Prod.ext rfl (add_sub_cancel_right _ _)))
    right_inv := fun x => Prod.ext rfl (Subtype.ext (sub_add_cancel _ _)) }

theorem marked_card (hp : p.Prime) (he : 0 < e) :
    (Finset.univ.filter (fun x : Primitive (p^e) => p ∣ x.val.2.val + 1)).card =
      (p^e)*(p^(e-1)) := by
  rw [← Fintype.card_subtype, Fintype.card_congr (markedEquiv hp he),
    Fintype.card_prod, Fintype.card_congr (multipleEquiv hp he), Fintype.card_fin,
    Fintype.card_fin]

end FareyMoment.Digits

#print axioms FareyMoment.Digits.primitive_card
#print axioms FareyMoment.Digits.marked_card
