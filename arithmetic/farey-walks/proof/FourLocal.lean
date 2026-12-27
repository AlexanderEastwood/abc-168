import FourDef

/-!
Oriented four-digit densities at a prime power. Prepending a digit b
maps (d,b*d-x) to (x,d). If d is a unit, the second component runs
through the whole ring. Otherwise only the unit and nonunit pattern
of two affine expressions is needed.
-/

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits Finset
open scoped Fin.CommRing
variable {n : ℕ} [NeZero n]

private theorem products_sum (n : ℕ) [NeZero n] :
    ∑ y : Fin n, productCount (y+1) = n^2 := by
  erw [Equiv.sum_comp (Equiv.addRight (1 : Fin n)) productCount]
  simp only [productCount, FactorPairs, Fintype.card_subtype, card_filter]
  rw [sum_comm]
  simp [Pair, pow_two]

private def affine (x d : Fin n) (hd : IsUnit d) : Fin n ≃ Fin n where
  toFun b := b*d-x
  invFun y := (y+x) * ↑hd.unit⁻¹
  left_inv b := by
    change (b*d-x+x) * ↑hd.unit⁻¹ = b
    rw [sub_add_cancel, mul_assoc, hd.mul_val_inv, mul_one]
  right_inv y := by
    change (y+x) * ↑hd.unit⁻¹ * ↑hd.unit - x = y
    rw [Units.inv_mul_cancel_right,add_sub_cancel_right]

private theorem local_unit_sum [IsLocalRing (Fin n)] (d : Fin n) (hd : IsUnit d) :
    ∑ y : Fin n, orientedCount d y = n^2 + (n - n.totient)^2 := by
  classical
  have h (y : Fin n) : orientedCount d y =
      productCount (y+1) + if ¬ IsUnit y then n - n.totient else 0 := by
    by_cases hy : IsUnit y
    · rw [unit_count d y hy,ite_eq_right (not_not.mpr hy),add_zero]
    have h1 : IsUnit (y+1) := by
      have h2 : IsUnit ((y+1) + -y) := by simp
      rcases IsLocalRing.isUnit_or_isUnit_of_isUnit_add h2 with h3|h3
      · exact h3
      · exact (hy (by simpa using h3.neg)).elim
    have hm : Unimod (d,y) := ⟨(0,↑hd.unit⁻¹), by simp [det,hd.mul_val_inv]⟩
    rw [local_nonunit_count d y hm hy, product_unit _ h1, ite_eq_left hy,
      Nat.add_sub_of_le (Nat.totient_le n)]
  have e : {x : Fin n // IsUnit x} ≃ (Fin n)ˣ :=
    ⟨fun x => x.property.unit, fun u => ⟨u,u.isUnit⟩,
      fun _ => Subtype.ext rfl, fun _ => Units.ext rfl⟩
  simp_rw [h]
  rw [sum_add_distrib, products_sum, ← sum_filter, sum_const, ← Fintype.card_subtype,
    Fintype.card_subtype_compl, Fintype.card_congr e, unit_card, Fintype.card_fin,
    smul_eq_mul, pow_two (n - n.totient)]

private theorem local_unit_total [IsLocalRing (Fin n)] (z : Primitive n) (hd : IsUnit z.val.2) :
    fourCount z = n^2 + (n - n.totient)^2 := by
  unfold fourCount
  erw [Equiv.sum_comp (affine z.val.1 z.val.2 hd) (orientedCount z.val.2)]
  exact local_unit_sum _ hd

private theorem diff_unit [IsLocalRing (Fin n)] (a d x : Fin n)
    (hd : ¬ IsUnit d) (hx : IsUnit x) : IsUnit (a*d-x) := by
  have h : IsUnit (a*d-x+(-a)*d) := by
    rw [show a*d-x+(-a)*d = -x by ring]
    exact hx.neg
  rcases IsLocalRing.isUnit_or_isUnit_of_isUnit_add h with h'|h'
  · exact h'
  · exact (hd (isUnit_of_mul_isUnit_right h')).elim

private theorem prev_unit [IsLocalRing (Fin n)] (z : Primitive n) (hd : ¬ IsUnit z.val.2)
    (a : Fin n) : IsUnit (a*z.val.2-z.val.1) := by
  apply diff_unit _ _ _ hd
  obtain ⟨v,hv⟩ := z.property
  have h : z.val.1*v.2 + z.val.2*(-v.1) = 1 := by
    simpa [det,sub_eq_add_neg] using hv
  rcases IsLocalRing.isUnit_or_isUnit_of_add_one h with h'|h'
  · exact isUnit_of_mul_isUnit_left h'
  · exact (hd (isUnit_of_mul_isUnit_left h')).elim

variable {p e : ℕ} [NeZero p]

theorem primitive_card_real_four (hp : p.Prime) (he : 0 < e) :
    (Fintype.card (Primitive (p^e)) : ℝ) =
      ((p : ℝ)^(e-1) * p)^2 - ((p : ℝ)^(e-1))^2 := by
  have hle : p^(e-1) ≤ p^e := Nat.pow_le_pow_right hp.pos (by omega)
  rw [primitive_card hp he, Nat.cast_sub (Nat.pow_le_pow_left hle 2)]
  conv_lhs => rw [← Nat.pow_pred_mul he]
  push_cast
  rfl

private theorem card_pos_four (n : ℕ) [NeZero n] :
    0 < (Fintype.card (Primitive n) : ℝ) := by
  have h : 0 < Fintype.card (Primitive n) :=
    Fintype.card_pos_iff.mpr ⟨⟨(1,0), (0,1), by simp [det]⟩⟩
  exact_mod_cast h

private theorem base_four (hp : p.Prime) (he : 0 < e) :
    uniformWeight (p^e) * ((1-(1/(p:ℝ))^2)*(1-1/(p:ℝ))) =
      ((p^e * (p^e).totient : ℕ) : ℝ) / ((p^e:ℕ):ℝ)^4 := by
  have hpos : 0 < (p:ℝ) := by exact_mod_cast hp.pos
  have hcard := card_pos_four (p^e)
  rw [uniformWeight, one_div, inv_mul_eq_div, div_eq_div_iff hcard.ne' (pow_ne_zero 4 (Nat.cast_ne_zero.mpr (NeZero.ne (p^e)))),
      primitive_card_real_four hp he, Nat.totient_prime_pow hp he, ← Nat.pow_pred_mul he]
  simp only [Nat.cast_mul, Nat.cast_sub hp.one_lt.le]
  push_cast
  field_simp

theorem four_unit (hp : p.Prime) (he : 0 < e) (z : Primitive (p^e)) (hd : IsUnit z.val.2) :
    fourMass z = uniformWeight (p^e) * (1-(1/(p:ℝ))^4) := by
  let := prime_power_local hp he
  have hpos : 0 < (p:ℝ) := by exact_mod_cast hp.pos
  have hcard := card_pos_four (p^e)
  have ht : p^e - (p^e).totient = p^(e-1) := by
    rw [Nat.totient_prime_pow hp he, Nat.mul_sub_left_distrib, Nat.pow_pred_mul he, mul_one,
      Nat.sub_sub_self (Nat.pow_le_pow_right hp.pos (by omega))]
  rw [fourMass, local_unit_total z hd, ht, uniformWeight, one_div, inv_mul_eq_div,
      div_eq_div_iff (pow_ne_zero 4 (Nat.cast_ne_zero.mpr (NeZero.ne (p^e)))) hcard.ne', primitive_card_real_four hp he,
      ← Nat.pow_pred_mul he]
  push_cast
  field_simp
  ring

theorem four_lower (hp : p.Prime) (he : 0 < e) (z : Primitive (p^e)) (hd : ¬ IsUnit z.val.2) :
    uniformWeight (p^e) * ((1-(1/(p:ℝ))^2)*(1-1/(p:ℝ))) ≤ fourMass z := by
  let := prime_power_local hp he
  rw [base_four hp he,fourMass]
  apply div_le_div_of_nonneg_right _ (by positivity)
  apply Nat.cast_le.mpr
  have h : ∀ b : Fin (p^e), (p^e).totient ≤
      orientedCount z.val.2 (b*z.val.2-z.val.1) := by
    intro b
    rw [unit_count _ _ (prev_unit z hd b)]
    exact product_lower _
  simpa only [sum_const, card_univ, Fintype.card_fin, smul_eq_mul, fourCount] using
    (Finset.sum_le_sum (s:=univ) (fun b _ => h b))

theorem four_eq (hp : p.Prime) (he : 0 < e) (z : Primitive (p^e)) (hd : ¬ IsUnit z.val.2)
    (hx : IsUnit (1-z.val.1)) :
    fourMass z = uniformWeight (p^e) * ((1-(1/(p:ℝ))^2)*(1-1/(p:ℝ))) := by
  let := prime_power_local hp he
  have h (b : Fin (p^e)) : orientedCount z.val.2 (b*z.val.2-z.val.1) = (p^e).totient := by
    apply unit_exact _ _ (prev_unit z hd b)
    rw [show b*z.val.2-z.val.1+1 = b*z.val.2-(-(1-z.val.1)) by ring]
    exact diff_unit _ _ _ hd hx.neg
  rw [base_four hp he,fourMass,fourCount]
  simp only [h, sum_const, card_univ, Fintype.card_fin, smul_eq_mul]

end FareyProfile
#print axioms FareyProfile.four_unit
#print axioms FareyProfile.four_lower
#print axioms FareyProfile.four_eq
