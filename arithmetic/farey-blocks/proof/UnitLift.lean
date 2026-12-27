import CountCRT

/-! A primitive pair admits a unit-producing digit over every nonzero
residue ring. Local choices are combined before taking any sign quotient. -/

namespace FareyProfile
open FareyMoment FareyMoment.Digits
open scoped Fin.CommRing

private def HasUnitDigit (n : ℕ) : Prop :=
  ∀ [NeZero n] (x : Primitive n), ∃ a : Fin n, IsUnit (a * x.val.2 - x.val.1)

private theorem primePowerDigit {p e : ℕ} (hp : p.Prime) (he : 0 < e) :
    HasUnitDigit (p^e) := by
  intro _ x
  let : NeZero p := ⟨hp.ne_zero⟩
  let := prime_power_local hp he
  obtain ⟨v, hv⟩ := x.property
  have h : x.val.1 * v.2 + x.val.2 * (-v.1) = 1 := by
    simpa [det, sub_eq_add_neg] using hv
  rcases IsLocalRing.isUnit_or_isUnit_of_add_one h with h₁ | h₂
  · refine ⟨0, ?_⟩
    rw [zero_mul, zero_sub]
    exact (isUnit_of_mul_isUnit_left h₁).neg
  · have hy : IsUnit x.val.2 := isUnit_of_mul_isUnit_left h₂
    have ht : IsUnit ((x.val.2 - x.val.1) + x.val.1) := by
      rwa [sub_add_cancel]
    rcases IsLocalRing.isUnit_or_isUnit_of_isUnit_add ht with hd | hx
    · exact ⟨1, by rwa [one_mul]⟩
    · exact ⟨0, by rw [zero_mul,zero_sub]; exact hx.neg⟩

private theorem combineDigits {l m : ℕ} [NeZero l] [NeZero m] (c : l.Coprime m)
    (hl : HasUnitDigit l) (hm : HasUnitDigit m) : HasUnitDigit (l*m) := by
  intro _ x
  obtain ⟨a,ha⟩ := hl (primitiveCRT c x).1
  obtain ⟨b,hb⟩ := hm (primitiveCRT c x).2
  refine ⟨(finCRT c).symm (a,b), ?_⟩
  rw [← isUnit_map_iff (finCRT c), map_sub, map_mul,
    RingEquiv.apply_symm_apply, Prod.isUnit_iff]
  exact ⟨ha,hb⟩

private theorem allUnitDigits (n : ℕ) (hn : 0 < n) : HasUnitDigit n := by
  refine Nat.recOnPrimePow (motive := fun k => 0 < k → HasUnitDigit k)
    (fun h => (lt_irrefl _ h).elim) ?_ ?_ n hn
  · intro _ _ _
    exact ⟨0, isUnit_of_subsingleton _⟩
  · intro m p e hp hnd he ih _ _ x
    have hm : m ≠ 0 := by
      rintro rfl
      exact hnd (dvd_zero _)
    let : NeZero p := ⟨hp.ne_zero⟩
    let : NeZero m := ⟨hm⟩
    have hc := (Nat.coprime_pow_left_iff he p m).mpr (hp.coprime_iff_not_dvd.mpr hnd)
    exact combineDigits hc (primePowerDigit hp he) (ih (Nat.pos_of_ne_zero hm)) x

/-- A digit can be chosen so the linear combination is a unit, including
at even levels and at levels with repeated prime factors. -/
theorem exists_digit_unit {n : ℕ} [NeZero n] (hn : 2 < n) (x : Primitive n) :
    ∃ a : Fin n, IsUnit (a * x.val.2 - x.val.1) :=
  allUnitDigits n (by omega) x

end FareyProfile

#print axioms FareyProfile.exists_digit_unit
