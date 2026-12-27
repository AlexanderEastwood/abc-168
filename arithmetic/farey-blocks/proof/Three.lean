import Digits

/-!
Three digits in the determinant graph. The first column is retained with
its orientation until the final projection to a vertex modulo sign.
-/

namespace FareyMoment.Digits
open scoped Fin.CommRing
variable {n : ℕ} [NeZero n]

/-- The oriented endpoint of a length-three word (a,b,c). -/
theorem three_word (w : Fin 3 → Fin n) :
    (run (initial n) w).u =
      (w 0 * (w 1 * w 2 - 1) - w 2, w 1 * w 2 - 1) := by
  change (w 2 * (w 1 * (w 0 * 1 + 0) + -1) + -(w 0 * 1 + 0),
          w 2 * (w 1 * (w 0 * 0 + 1) + -0) + -(w 0 * 0 + 1)) = _
  apply Prod.ext <;> dsimp <;> ring

theorem three_digits (a b c : Fin n) :
    (run (initial n) ![a,b,c]).u = (a * (b*c - 1) - c, b*c - 1) :=
  three_word ![a,b,c]

theorem three_iff (w : Fin 3 → Fin n) (x d : Fin n) :
    (run (initial n) w).u = (x,d) ↔
      w 1 * w 2 = d+1 ∧ w 0 * d = x + w 2 := by
  rw [three_word, Prod.mk.injEq]
  constructor
  · rintro ⟨ha,hb⟩
    rw [hb] at ha
    exact ⟨sub_eq_iff_eq_add.mp hb, sub_eq_iff_eq_add.mp ha⟩
  · rintro ⟨hb,ha⟩
    rw [sub_eq_iff_eq_add.mpr hb]
    exact ⟨sub_eq_iff_eq_add.mpr ha, rfl⟩

abbrev OrientedWords (x d : Fin n) :=
  {w : Fin 3 → Fin n // (run (initial n) w).u = (x,d)}

abbrev FactorPairs (z : Fin n) := {p : Pair n // p.1 * p.2 = z}

def orientedCount (x d : Fin n) : ℕ := Fintype.card (OrientedWords x d)

def productCount (z : Fin n) : ℕ := Fintype.card (FactorPairs z)

/-- If d is a unit, the last two digits determine the first by a*d=x+c. -/
noncomputable def unitEquiv (x d : Fin n) (hd : IsUnit d) :
    OrientedWords x d ≃ FactorPairs (d+1) where
  toFun w := ⟨(w.val 1, w.val 2), ((three_iff _ _ _).mp w.property).1⟩
  invFun p := ⟨![(x+p.val.2)*↑(hd.unit⁻¹), p.val.1, p.val.2], by
    rw [three_iff]
    refine ⟨p.property, ?_⟩
    change (x+p.val.2)*↑(hd.unit⁻¹)*↑hd.unit = _
    rw [mul_assoc, Units.inv_mul, mul_one]
    rfl⟩
  left_inv w := by
    apply Subtype.ext
    funext i
    fin_cases i
    · apply hd.mul_right_cancel
      change (x+w.val 2)*↑(hd.unit⁻¹)*↑hd.unit = w.val 0*d
      rw [mul_assoc, Units.inv_mul, mul_one, ((three_iff _ _ _).mp w.property).2]
    · rfl
    · rfl
  right_inv p := Subtype.ext rfl

theorem unit_count (x d : Fin n) (hd : IsUnit d) :
    orientedCount x d = productCount (d+1) :=
  Fintype.card_congr (unitEquiv x d hd)

private theorem signed_end (f : Frame n) (y : Vertex n) :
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

theorem vertex_not_fixed (hn : 2 < n) (y : Vertex n) : y.val ≠ -y.val := by
  intro h
  obtain ⟨v, hv⟩ := ((canon_iff _).mp y.property).1
  have he : det (-y.val) v = -det y.val v := by
    simp only [det, Prod.fst_neg, Prod.snd_neg]
    ring
  rw [← h, hv] at he
  have hz : ((2 : ℕ) : Fin n) = 0 := by
    rw [Nat.cast_ofNat, ← one_add_one_eq_two]
    exact eq_neg_iff_add_eq_zero.mp he
  exact hn.not_ge (Nat.le_of_dvd (by decide) (Fin.natCast_eq_zero.mp hz))

theorem three_kernel (hn : 2 < n) (y : Vertex n) :
    (A n ^ 3) (base n) y =
      orientedCount y.val.1 y.val.2 + orientedCount (-y.val.1) (-y.val.2) := by
  rw [← initial_vertex, ← word_count hn]
  have h (w : Fin 3 → Fin n) :
      endpoint (initial n) w = y ↔
      (run (initial n) w).u = y.val ∨ (run (initial n) w).u = -y.val :=
    signed_end _ _
  simp only [h, orientedCount, OrientedWords, Fintype.card_subtype]
  rw [Finset.filter_or, Finset.card_union_of_disjoint]
  · rfl
  · exact Finset.disjoint_filter.mpr fun _ _ ha hb => vertex_not_fixed hn y (ha.symm.trans hb)

theorem three_unit_kernel (hn : 2 < n) (y : Vertex n) (hd : IsUnit y.val.2) :
    (A n ^ 3) (base n) y = productCount (y.val.2+1) + productCount (1-y.val.2) := by
  rw [three_kernel hn, unit_count _ _ hd, unit_count _ _ hd.neg, neg_add_eq_sub]

theorem unit_card (n : ℕ) [NeZero n] : Fintype.card (Fin n)ˣ = n.totient := by
  cases n with
  | zero => exact (NeZero.ne 0 rfl).elim
  | succ k => exact ZMod.card_units_eq_totient (k+1)

private def firstUnit (z : Fin n) (u : (Fin n)ˣ) : FactorPairs z :=
  ⟨(u, ↑u⁻¹*z), Units.mul_inv_cancel_left u z⟩

private def secondUnit (z : Fin n) (u : (Fin n)ˣ) : FactorPairs z :=
  ⟨(z*↑u⁻¹, u), Units.inv_mul_cancel_right z u⟩

theorem product_lower (z : Fin n) : n.totient ≤ productCount z := by
  rw [← unit_card]
  apply Fintype.card_le_of_injective (firstUnit z)
  exact fun _ _ h => Units.ext (congrArg (fun p => p.val.1) h)

/-- If z is a nonunit the first-unit and second-unit families are disjoint. -/
theorem product_lower_double (z : Fin n) (hz : ¬ IsUnit z) :
    2 * n.totient ≤ productCount z := by
  rw [← unit_card, two_mul, ← Fintype.card_sum]
  have dis (a b : (Fin n)ˣ) (e : firstUnit z a = secondUnit z b) : False := by
    have he : ↑a⁻¹ * z = (b : Fin n) := congrArg (fun p => p.val.2) e
    exact hz (isUnit_of_mul_isUnit_right (he.symm ▸ b.isUnit))
  apply Fintype.card_le_of_injective (Sum.elim (firstUnit z) (secondUnit z))
  rintro (a|a) (b|b) h
  · exact congrArg Sum.inl (Units.ext (congrArg (fun p => p.val.1) h))
  · exact (dis a b h).elim
  · exact (dis b a h.symm).elim
  · exact congrArg Sum.inr (Units.ext (congrArg (fun p => p.val.2) h))

theorem product_unit (z : Fin n) (hz : IsUnit z) : productCount z = n.totient := by
  refine Nat.le_antisymm ?_ (product_lower z)
  rw [← unit_card]
  have ht (p : FactorPairs z) : IsUnit p.val.1 :=
    isUnit_of_mul_isUnit_left (p.property.symm ▸ hz)
  apply Fintype.card_le_of_injective (fun p => (ht p).unit)
  intro a b h
  have e : a.val.1 = b.val.1 := congrArg Units.val h
  apply Subtype.ext
  refine Prod.ext e ((ht a).mul_left_cancel ?_)
  rw [a.property, e, b.property]

/-- Whenever a*d-x is a unit for every a, a determines c and then b. -/
noncomputable def firstEquiv (x d : Fin n) (hc : ∀ a, IsUnit (a*d-x)) :
    OrientedWords x d ≃ Fin n where
  toFun w := w.val 0
  invFun a := ⟨![a, (d+1)*↑(hc a).unit⁻¹, a*d-x], by
    rw [three_iff]
    refine ⟨Units.inv_mul_cancel_right (d+1) (hc a).unit, ?_⟩
    change a*d = x + (a*d-x)
    ring⟩
  left_inv w := by
    obtain ⟨hb, ha⟩ := (three_iff _ _ _).mp w.property
    have e : w.val 0*d-x = w.val 2 := by rw [ha, add_sub_cancel_left]
    apply Subtype.ext
    funext i
    fin_cases i
    · rfl
    · apply (hc (w.val 0)).mul_right_cancel
      change (d+1)*↑(hc (w.val 0)).unit⁻¹*↑(hc (w.val 0)).unit = w.val 1*(w.val 0*d-x)
      rw [Units.inv_mul_cancel_right, e, hb]
    · exact e
  right_inv _ := rfl

theorem local_nonunit_count [IsLocalRing (Fin n)] (x d : Fin n)
    (h : Unimod (x,d)) (hd : ¬ IsUnit d) : orientedCount x d = n := by
  obtain ⟨v, hv⟩ := h
  have hx : IsUnit x := by
    have e : x*v.2 + d*(-v.1) = 1 := by simpa [det, sub_eq_add_neg] using hv
    rcases IsLocalRing.isUnit_or_isUnit_of_add_one e with hu|hu
    · exact isUnit_of_mul_isUnit_left hu
    · exact (hd (isUnit_of_mul_isUnit_left hu)).elim
  have hc (a : Fin n) : IsUnit (a*d-x) := by
    have e : IsUnit ((a*d-x) + (-a)*d) := by
      rw [show a*d-x + (-a)*d = -x by ring]
      exact hx.neg
    rcases IsLocalRing.isUnit_or_isUnit_of_isUnit_add e with hu|hu
    · exact hu
    · exact (hd (isUnit_of_mul_isUnit_right hu)).elim
  exact (Fintype.card_congr (firstEquiv x d hc)).trans (Fintype.card_fin n)

theorem local_bound [IsLocalRing (Fin n)] (x d : Fin n) (h : Unimod (x,d)) :
    n.totient ≤ orientedCount x d := by
  by_cases hd : IsUnit d
  · rw [unit_count _ _ hd]
    exact product_lower _
  · rw [local_nonunit_count _ _ h hd]
    exact Nat.totient_le _

/-- The extra factor of two is present whenever d+1 is a nonunit.
This conclusion holds for any modulus n when d itself is a unit. -/
theorem unit_double (x d : Fin n) (hd : IsUnit d) (hz : ¬ IsUnit (d+1)) :
    2 * n.totient ≤ orientedCount x d := by
  rw [unit_count x d hd]
  exact product_lower_double _ hz

theorem unit_exact (x d : Fin n) (hd : IsUnit d) (hz : IsUnit (d+1)) :
    orientedCount x d = n.totient := by
  rw [unit_count x d hd, product_unit _ hz]

variable {p e : ℕ} [NeZero p]

theorem prime_power_local (hp : p.Prime) (he : 0 < e) :
    IsLocalRing (Fin (p^e)) := by
  let : Fact p.Prime := ⟨hp⟩
  let : NeZero e := ⟨he.ne'⟩
  exact (ZMod.finEquiv (p^e)).symm.isLocalRing

private theorem fin_unit_cast (a : ℕ) :
    IsUnit (a : Fin n) ↔ a.Coprime n := by
  cases n with
  | zero => exact (NeZero.ne 0 rfl).elim
  | succ k => exact ZMod.isUnit_iff_coprime a (k+1)

theorem prime_power_unit (hp : p.Prime) (he : 0 < e) (a : ℕ) :
    IsUnit (a : Fin (p^e)) ↔ ¬ p ∣ a := by
  rw [fin_unit_cast, Nat.coprime_pow_right_iff he, Nat.coprime_comm,
    hp.coprime_iff_not_dvd]

theorem prime_power_nonunit_count (hp : p.Prime) (he : 0 < e) (x d : Fin (p^e))
    (h : Unimod (x,d)) (hd : p ∣ d.val) : orientedCount x d = p^e := by
  let := prime_power_local hp he
  apply local_nonunit_count x d h
  have e' := prime_power_unit hp he d.val
  rw [Fin.cast_val_eq_self] at e'
  exact fun hu => e'.mp hu hd

theorem prime_power_exact (hp : p.Prime) (he : 0 < e) (x d : Fin (p^e))
    (hd : ¬ p ∣ d.val) (hz : ¬ p ∣ d.val + 1) :
    orientedCount x d = (p^e).totient := by
  have hu := (prime_power_unit hp he d.val).mpr hd
  have hv := (prime_power_unit hp he (d.val+1)).mpr hz
  rw [Fin.cast_val_eq_self] at hu
  rw [Nat.cast_add, Nat.cast_one, Fin.cast_val_eq_self] at hv
  exact unit_exact _ _ hu hv

/-- Uniform lower bound for every primitive oriented pair modulo p^e.
The indicator uses the integer representative of the second coordinate. -/
theorem prime_power_bound (hp : p.Prime) (he : 0 < e) (x d : Fin (p^e))
    (h : Unimod (x,d)) :
    (p^e).totient * (1 + if p ∣ d.val + 1 then 1 else 0) ≤ orientedCount x d := by
  let := prime_power_local hp he
  by_cases hz : p ∣ d.val + 1
  · have ed := prime_power_unit hp he d.val
    rw [Fin.cast_val_eq_self] at ed
    have hd := ed.mpr (fun hdiv => hp.not_dvd_one ((Nat.dvd_add_right hdiv).mp hz))
    have ez := prime_power_unit hp he (d.val+1)
    rw [Nat.cast_add, Nat.cast_one, Fin.cast_val_eq_self] at ez
    rw [ite_eq_left hz, mul_comm]
    exact unit_double x d hd (fun hu => ez.mp hu hz)
  · rw [ite_eq_right hz, add_zero, mul_one]
    exact local_bound x d h

end FareyMoment.Digits

#print axioms FareyMoment.Digits.three_digits
#print axioms FareyMoment.Digits.unit_count
#print axioms FareyMoment.Digits.three_unit_kernel
#print axioms FareyMoment.Digits.prime_power_nonunit_count
#print axioms FareyMoment.Digits.prime_power_bound
#print axioms FareyMoment.Digits.prime_power_exact
