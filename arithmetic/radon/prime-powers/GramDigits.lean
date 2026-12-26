import Types
import Fiber

/-!
# Congruence depth of direction slopes and selected lags
-/
namespace PPR
namespace Gram

/-- Keep a low block of q possible digits and compare the remaining digits. -/
theorem block {q a b i j m : ℕ} (ha : a<q) (hb : b<q) :
    a+q*i ≡ b+q*j [MOD q*m] ↔ a=b ∧ i ≡ j [MOD m] := by
  have hq : q ≠ 0 := by omega
  constructor
  · intro h
    have low := h.of_dvd (Nat.dvd_mul_right q m)
    unfold Nat.ModEq at low
    rw [Nat.add_mul_mod_self_left,Nat.add_mul_mod_self_left,
      Nat.mod_eq_of_lt ha,Nat.mod_eq_of_lt hb] at low
    subst b
    exact ⟨rfl,Nat.ModEq.mul_left_cancel' hq (Nat.ModEq.add_left_cancel' _ h)⟩
  · rintro ⟨rfl,h⟩
    exact (h.mul_left' _).add_left _

variable {p r s k e : ℕ}

/-- This common direction digit statement is only used for matching charts. -/
theorem slope_agree (hp : 0<p) {d t : Dir p r s}
    (chart : d.1.isLeft=t.1.isLeft) (hk : 1≤k) :
    slope d ≡ slope t [MOD p^(r+k)] ↔ agree k d t := by
  have eq : p^(r+k)=p^(r+1)*p^(k-1) := by rw [←pow_add];congr 1;omega
  have k0 : k ≠ 0 := by omega
  rcases d with ⟨x,i⟩
  rcases t with ⟨y,j⟩
  cases x with
  | inl u =>
    cases y with
    | inr v => simp at chart
    | inl v =>
      rw [eq]
      simp only [slope,agree,k0,false_or,Sum.inl.injEq]
      rw [block u.isLt v.isLt,Fin.ext_iff]
  | inr u =>
    cases y with
    | inl v => simp at chart
    | inr v =>
      have low (a : Fin (p^r)) : p*a.val < p^(r+1) := by
        rw [Nat.pow_succ']
        exact Nat.mul_lt_mul_of_pos_left a.isLt hp
      rw [eq]
      simp only [slope,agree,k0,false_or,Sum.inr.injEq]
      rw [block (low u) (low v),Fin.ext_iff,Nat.mul_right_inj (Nat.ne_of_gt hp)]

/-- Correctly signed classes use low representatives 1,...,(p−1)/2. -/
theorem shift_eq (hp : 2<p) (r : ℕ) (he : 1≤e) (a b : Lag p s) :
    (↑(shift r a) : ZMod (p^(r+e))) = ↑(shift r b) ↔ agree e a b := by
  have pa : a.1.val+1 < p := by omega
  have pb : b.1.val+1 < p := by omega
  have pp : p^r ≠ 0 := pow_ne_zero _ (by omega)
  have ee : p^e=p*p^(e-1) := by
    rw [←Nat.pow_succ'];congr 1;omega
  rw [ZMod.natCast_eq_natCast_iff]
  unfold shift
  rw [pow_add,Nat.ModEq.mul_left_cancel_iff' pp,ee,block pa pb]
  simp [agree,show e≠0 by omega,Fin.ext_iff]

private theorem base_ne {q : ℕ} (h : 0<q) (l : q<p) (v r : ℕ) (he : 1≤e) :
    (↑(p^r * (q + p*v)) : ZMod (p^(r+e))) ≠ 0 := by
  intro bad
  rw [ZMod.natCast_eq_zero_iff,pow_add,Nat.mul_dvd_mul_iff_left (Nat.pow_pos (by omega))] at bad
  have d : p ∣ q + p*v :=
    Nat.dvd_trans (show p ∣ p^e by simpa using Nat.pow_dvd_pow p he) bad
  rw [Nat.dvd_iff_mod_eq_zero,Nat.add_mul_mod_self_left,Nat.mod_eq_of_lt l] at d
  omega

theorem shift_ne (hp : 2<p) (r : ℕ) (he : 1≤e) (a : Lag p s) :
    (↑(shift r a) : ZMod (p^(r+e))) ≠ 0 :=
  base_ne (q:=a.1.val+1) (by omega) (by omega) a.2.val r he

theorem shift_not_neg (hp : 2<p) (r : ℕ) (he : 1≤e) (a b : Lag p s) :
    (↑(shift r a) : ZMod (p^(r+e))) ≠ -↑(shift r b) := by
  have bound : a.1.val+1+(b.1.val+1) < p := by omega
  have eq : shift r a + shift r b =
      p^r * ((a.1.val+1+(b.1.val+1)) + p*(a.2.val+b.2.val)) := by unfold shift;ring
  rw [←sub_ne_zero,sub_neg_eq_add,←Nat.cast_add,eq]
  exact base_ne (by omega) bound _ r he

theorem shift_low {f : ℕ} (hf : f ≤ r) (a : Lag p s) :
    (↑(shift r a) : ZMod (p^f)) = 0 := by
  rw [ZMod.natCast_eq_zero_iff]
  exact dvd_mul_of_dvd_left (Nat.pow_dvd_pow p hf) _

end Gram
end PPR
