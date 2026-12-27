import TiltProduct

/-! Exact probabilities for a deep mark and for a nonunit second coordinate
under the uniform measure on primitive columns modulo a prime power. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits Finset
open scoped Fin.CommRing

variable {p e : ℕ} [NeZero p]

private theorem second_unit_iff (hp : p.Prime) (he : 0 < e) (d : Fin (p^e)) :
    IsUnit d ↔ ¬ p ∣ d.val := by
  simpa only [Fin.cast_val_eq_self] using prime_power_unit hp he d.val

private theorem deep_card_pos (n : ℕ) [NeZero n] :
    0 < (Fintype.card (Primitive n):ℝ) := by
  have : Nonempty (Primitive n) := ⟨wordColumn ![0,0,0]⟩
  positivity

omit [NeZero p] in
private def deepMultiples (hp : p.Prime) (j : ℕ) (hje : j ≤ e) :
    {d : Fin (p^e) // p^j ∣ d.val} ≃ Fin (p^(e-j)) := by
  have pos := pow_pos hp.pos j
  have hn := Nat.pow_sub_mul_pow p hje
  exact {
    toFun := fun d => ⟨d.val.val / p^j, by
      rw [Nat.div_lt_iff_lt_mul pos, hn]
      exact d.val.isLt⟩
    invFun := fun i => ⟨⟨i.val * p^j, by
      simpa only [hn] using Nat.mul_lt_mul_of_pos_right i.isLt pos⟩,
      dvd_mul_left _ _⟩
    left_inv := fun d => Subtype.ext (Fin.ext (Nat.div_mul_cancel d.property))
    right_inv := fun i => Fin.ext (Nat.mul_div_cancel i.val pos) }

private def deepEquiv (hp : p.Prime) (he : 0 < e) (j : ℕ) (hj : 0 < j) (hje : j ≤ e) :
    {x : Primitive (p^e) // p^j ∣ x.val.2.val + 1} ≃
      Fin (p^e) × {d : Fin (p^e) // p^j ∣ d.val} := by
  have shift (d : Fin (p^e)) : p^j ∣ d.val+1 ↔ p^j ∣ (d+1).val := by
    rw [show d+1 = ((d.val+1 : ℕ) : Fin (p^e)) by
      rw [Nat.cast_add,Nat.cast_one,Fin.cast_val_eq_self],
      Fin.val_natCast, Nat.dvd_mod_iff (Nat.pow_dvd_pow p hje)]
  exact {
    toFun := fun x => (x.val.val.1,⟨x.val.val.2+1,(shift _).mp x.property⟩)
    invFun := fun y =>
      have hd : p^j ∣ (y.2.val-1).val+1 := (shift _).mpr (by
        rw [sub_add_cancel]
        exact y.2.property)
      have hu : IsUnit (y.2.val-1) := (second_unit_iff hp he _).mpr (by
        intro h
        exact hp.not_dvd_one ((Nat.dvd_add_right h).mp
          (dvd_trans (dvd_pow_self p hj.ne') hd)))
      ⟨⟨(y.1,y.2.val-1),(-↑hu.unit⁻¹,0),by simp [det,hu.mul_val_inv]⟩,hd⟩
    left_inv := fun _ => Subtype.ext (Subtype.ext (Prod.ext rfl (add_sub_cancel_right _ _)))
    right_inv := fun _ => Prod.ext rfl (Subtype.ext (sub_add_cancel _ _)) }

theorem deep_mark_mass (hp : p.Prime) (he : 0 < e) (j : ℕ) (hj : 0 < j) (hje : j ≤ e) :
    (∑ x : Primitive (p^e), if p^j ∣ x.val.2.val+1 then uniformWeight (p^e) else 0) =
      (1/(p:ℝ))^j / (1-(1/(p:ℝ))^2) := by
  rw [← sum_filter, sum_const, nsmul_eq_mul, ← Fintype.card_subtype,
    Fintype.card_congr (deepEquiv hp he j hj hje), Fintype.card_prod,
    Fintype.card_congr (deepMultiples hp j hje), Fintype.card_fin, Fintype.card_fin,
    uniformWeight, ← mul_div_assoc, mul_one]
  have hp1 : 1 < (p:ℝ) := by exact_mod_cast hp.one_lt
  have hp0 : 0 < (p:ℝ) := by linarith
  have hlt : 1/(p:ℝ) < 1 := (div_lt_iff₀ hp0).mpr (by linarith)
  have hpos : 0 < 1-(1/(p:ℝ))^2 := by nlinarith [show 0 < 1/(p:ℝ) by positivity]
  rw [div_eq_div_iff (deep_card_pos _).ne' hpos.ne', primitive_card_real_four hp he]
  push_cast
  rw [one_div_pow (p:ℝ) j,pow_sub₀ (p:ℝ) hp0.ne' hje, pow_sub₀ (p:ℝ) hp0.ne' he]
  field_simp
  ring

private def unitSecondEquiv (hp : p.Prime) (he : 0 < e) :
    {z : Primitive (p^e) // ¬ p ∣ z.val.2.val} ≃ Fin (p^e) × (Fin (p^e))ˣ where
  toFun z := (z.val.val.1, ((second_unit_iff hp he _).mpr z.property).unit)
  invFun y := ⟨⟨(y.1,y.2),(-↑(y.2⁻¹),0),by simp [det]⟩,(second_unit_iff hp he _).mp y.2.isUnit⟩
  left_inv _ := Subtype.ext (Subtype.ext rfl)
  right_inv _ := Prod.ext rfl (Units.ext rfl)

theorem nonunit_mass (hp : p.Prime) (he : 0 < e) :
    (∑ x : Primitive (p^e), if p ∣ x.val.2.val then uniformWeight (p^e) else 0) =
      (1/(p:ℝ))/(1+1/(p:ℝ)) := by
  have hpos : 0 < (p:ℝ) := by exact_mod_cast hp.pos
  have hunit :
      (∑ x : Primitive (p^e) with ¬ p ∣ x.val.2.val, uniformWeight (p^e)) =
        1 / (1+1/(p:ℝ)) := by
    rw [sum_const, nsmul_eq_mul, ← Fintype.card_subtype,
      Fintype.card_congr (unitSecondEquiv hp he), Fintype.card_prod,
      Fintype.card_fin, unit_card, uniformWeight, ← mul_div_assoc, mul_one,
      div_eq_div_iff (deep_card_pos _).ne' (by positivity), primitive_card_real_four hp he,
      Nat.totient_prime_pow hp he, ← Nat.pow_pred_mul he]
    simp only [Nat.cast_mul, Nat.cast_sub hp.one_lt.le]
    push_cast
    field_simp
    ring
  have hs := sum_filter_add_sum_filter_not univ (fun x : Primitive (p^e) => p ∣ x.val.2.val)
    (fun _ => uniformWeight (p^e))
  rw [stat_sum,hunit] at hs
  rw [← sum_filter,eq_sub_of_add_eq hs]
  field_simp
  ring

end FareyProfile
#print axioms FareyProfile.deep_mark_mass
#print axioms FareyProfile.nonunit_mass
