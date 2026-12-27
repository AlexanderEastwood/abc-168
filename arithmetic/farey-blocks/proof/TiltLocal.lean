import Assembly
/-!
A tilted test for one orientation of the length-three law. The failure
of the mark is equivalent to both the second and third digits being units.
The upper bounds are uniform in the prime power, including powers of 3.
-/

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits Finset
open scoped Fin.CommRing
variable {n : ℕ} [NeZero n]

def tilt (p : ℕ) {n : ℕ} [NeZero n] (x : Primitive n) : ℝ :=
  if marked p x then 3/4 else 1

def threeMass {n : ℕ} [NeZero n] (x : Primitive n) : ℝ :=
  (localCount x:ℝ)/(n:ℝ)^3

theorem tilt_positive (p : ℕ) (x : Primitive n) : 0 < tilt p x := by
  unfold tilt
  split <;> norm_num

theorem threeMass_sum (n : ℕ) [NeZero n] : (∑ x : Primitive n, threeMass x) = 1 := by
  simp only [threeMass, ← sum_div, ← Nat.cast_sum, localCount_sum, Nat.cast_pow]
  rw [div_self (pow_ne_zero 3 (Nat.cast_ne_zero.mpr (NeZero.ne n)))]

private theorem threeMass_unmarked (p : ℕ) (n : ℕ) [NeZero n] :
    (∑ x : Primitive n, if ¬ marked p x then threeMass x else 0) =
      (Fintype.card {w : Fin 3 → Fin n // ¬ marked p (wordColumn w)} : ℝ) / (n:ℝ)^3 := by
  have aux (x : Primitive n) : localCount x =
      ∑ w : Fin 3 → Fin n, if wordColumn w = x then 1 else 0 := by
    simp only [localCount, orientedCount, OrientedWords, Fintype.card_subtype, card_filter]
    apply sum_congr rfl
    intro w _
    have e : (run (initial n) w).u = (x.val.1, x.val.2) ↔ wordColumn w = x :=
      ⟨fun h => Subtype.ext h, fun h => congrArg Subtype.val h⟩
    simp only [e]
  rw [← sum_filter, Fintype.card_subtype]
  simp only [threeMass,← sum_div,← Nat.cast_sum,aux]
  rw [sum_comm]
  simp

variable {p e : ℕ} [NeZero p]

private theorem unmarked_iff (hp : p.Prime) (he : 0 < e)
    (w : Fin 3 → Fin (p^e)) :
    ¬ marked p (wordColumn w) ↔ IsUnit (w 1) ∧ IsUnit (w 2) := by
  simp only [marked, decide_eq_true_eq]
  rw [← prime_power_unit hp he, Nat.cast_add, Nat.cast_one, Fin.cast_val_eq_self]
  change IsUnit ((run (initial (p^e)) w).u.2 + 1) ↔ _
  rw [three_word, Prod.snd, sub_add_cancel]
  exact ⟨fun h => ⟨isUnit_of_mul_isUnit_left h, isUnit_of_mul_isUnit_right h⟩,
    fun h => h.1.mul h.2⟩

private def unmarked_equiv (hp : p.Prime) (he : 0 < e) :
    {w : Fin 3 → Fin (p^e) // ¬ marked p (wordColumn w)} ≃
      Fin (p^e) × (Fin (p^e))ˣ × (Fin (p^e))ˣ where
  toFun w := (w.val 0, ((unmarked_iff hp he _).mp w.property).1.unit,
    ((unmarked_iff hp he _).mp w.property).2.unit)
  invFun y := ⟨![y.1,↑y.2.1,↑y.2.2], (unmarked_iff hp he _).mpr ⟨y.2.1.isUnit,y.2.2.isUnit⟩⟩
  left_inv w := by
    apply Subtype.ext
    funext i
    fin_cases i <;> rfl
  right_inv _ := Prod.ext rfl (Prod.ext (Units.ext rfl) (Units.ext rfl))

theorem threeMass_unmarked_prime (hp : p.Prime) (he : 0 < e) :
    (∑ x : Primitive (p^e), if ¬ marked p x then threeMass x else 0) =
      (1-1/(p:ℝ))^2 := by
  have hpos : 0 < (p:ℝ) := by exact_mod_cast hp.pos
  rw [threeMass_unmarked, Fintype.card_congr (unmarked_equiv hp he),
    Fintype.card_prod, Fintype.card_prod, Fintype.card_fin, unit_card,
    Nat.totient_prime_pow hp he, ← Nat.pow_pred_mul he]
  simp only [Nat.cast_mul, Nat.cast_sub hp.one_lt.le]
  push_cast
  field_simp

theorem tilt_word_exact (hp : p.Prime) (he : 0 < e) :
    (∑ x : Primitive (p^e), threeMass x * tilt p x) =
      3/4 + (1-1/(p:ℝ))^2/4 := by
  have h (x : Primitive (p^e)) : threeMass x * tilt p x =
      (3/4)*threeMass x + (if ¬ marked p x then threeMass x else 0)/4 := by
    unfold tilt
    cases marked p x <;> norm_num <;> ring
  simp_rw [h]
  rw [sum_add_distrib,← mul_sum,← sum_div,threeMass_sum,threeMass_unmarked_prime hp he,mul_one]

theorem tilt_uniform_exact (hp : p.Prime) (he : 0 < e) (ho : 2 < p) :
    (∑ x : Primitive (p^e), uniformWeight (p^e) / tilt p x) =
      1 + rate (1/(p:ℝ))/3 := by
  have h (x : Primitive (p^e)) : uniformWeight (p^e)/tilt p x =
      uniformWeight (p^e) + (if marked p x then uniformWeight (p^e) else 0)/3 := by
    unfold tilt
    cases marked p x <;> norm_num
    ring
  have hit : (∑ x : Primitive (p^e), if marked p x then uniformWeight (p^e) else 0) =
      rate (1/(p:ℝ)) := (site hp he ho).hit true
  have pr : (∑ _x : Primitive (p^e), uniformWeight (p^e)) = 1 := (site hp he ho).prob
  simp_rw [h]
  rw [sum_add_distrib,← sum_div,hit,pr]

theorem tilt_local (hp : p.Prime) (he : 0 < e) (ho : 2 < p) :
    (∑ x : Primitive (p^e), threeMass x * tilt p x) ≤ Real.exp (-(1/(p:ℝ))*(5/12)) ∧
    (∑ x : Primitive (p^e), uniformWeight (p^e) / tilt p x) ≤ Real.exp ((1/(p:ℝ))*(3/8)) := by
  rw [tilt_word_exact hp he,tilt_uniform_exact hp he ho]
  have hu : 1/(p:ℝ) ≤ 1/3 := one_div_le_one_div_of_le (by norm_num) (by exact_mod_cast ho)
  have hx : 0 ≤ 1/(p:ℝ) := by positivity
  constructor
  · refine le_trans ?_ (Real.add_one_le_exp _)
    nlinarith only [mul_nonneg hx (sub_nonneg.mpr hu)]
  · refine le_trans ?_ (Real.add_one_le_exp _)
    have hsq : (1/(p:ℝ))^2 ≤ 1/9 := by nlinarith
    have hr : rate (1/(p:ℝ)) ≤ (1/(p:ℝ))*(9/8) := by
      rw [rate,div_le_iff₀ (by linarith : 0 < 1-(1/(p:ℝ))^2)]
      nlinarith only [mul_nonneg hx (sub_nonneg.mpr hsq)]
    linarith

end FareyProfile
#print axioms FareyProfile.threeMass_unmarked_prime
#print axioms FareyProfile.tilt_local
