import Types

/-!
# Closed form for the number of redundant energies

The formula needs oddness because lags counts only one sign. We first
telescope the untruncated difference over the integers and prove its
nonnegativity before returning to the natural numbers.
-/

namespace PPR
namespace Closed
variable {p r s : ℕ}

theorem first (ho : 2 < p) (r : ℕ) :
    target p r 1 = directions p (r+1)*lags p 1 := by
  have h : 1 ≤ (p-1)/2 := by omega
  simp [target,lags]
  let n := directions p (r+1)
  have step (m : ℕ) (hm : 1 ≤ m) : n+n*(m-1)=n*m := by
    calc
      _ = n*1+n*(m-1) := by rw [Nat.mul_one]
      _ = n*(1+(m-1)) := (Nat.mul_add _ _ _).symm
      _ = n*m := by rw [show 1+(m-1)=m by omega]
  exact step _ h

theorem increment (ho : 2 < p) (hs : 1 ≤ s) (r : ℕ) :
    (↑(directions p (r+(s+1))*lags p (s+1)):ℤ) - target p r (s+1) =
      ((↑(directions p (r+s)*lags p s):ℤ) - target p r s) +
      ((directions p (r+(s+1)):ℤ) - directions p (r+s)) * ((lags p s:ℤ)-1) := by
  have mono : lags p s ≤ lags p (s+1) := by
    simp [lags,show s ≠ 0 by omega]
    exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by omega) (by omega))
  unfold target
  rw [Finset.sum_Icc_succ_top (by omega),Nat.add_sub_cancel]
  push_cast [Nat.cast_sub mono]
  ring

theorem gap (odd : Odd p) (ho : 2 < p) (hs : 1 ≤ s) (r : ℕ) :
    2 * ((↑(directions p (r+s) * lags p s):ℤ) - target p r s) =
      (p:ℤ)^r * ((p:ℤ)^(s-1)-1) * ((p-1 : ℤ)*((p:ℤ)^(s-1)-1)-4) := by
  induction s, hs using Nat.le_induction with
  | base => rw [first ho r];norm_num
  | succ s hs ih =>
    have half : 2 * (↑((p-1)/2):ℤ) = (p:ℤ) - 1 := by
      have h := Nat.odd_iff.mp odd
      omega
    have lag : 2*((lags p s:ℤ)-1) = ((p:ℤ)-1)*(p:ℤ)^(s-1)-2 := by
      rw [lags,ite_eq_right (by omega),Nat.cast_mul,Nat.cast_pow,mul_sub,
        ←mul_assoc,half,mul_one]
    have dr (j : ℕ) (hj : 1 ≤ j) :
        (directions p (r+j):ℤ) = ((p:ℤ)+1)*(p:ℤ)^r*(p:ℤ)^(j-1) := by
      unfold directions
      rw [show r+j-1=r+(j-1) by omega]
      push_cast
      rw [pow_add,←mul_assoc]
    rw [increment ho hs r,mul_add,ih,mul_left_comm (2:ℤ) _ ((lags p s:ℤ)-1),lag,
      dr (s+1) (by omega),dr s hs,Nat.add_sub_cancel]
    have prec : (p:ℤ)^s=(p:ℤ)^(s-1)*p := by rw [←pow_succ,Nat.sub_add_cancel hs]
    rw [prec]
    ring


/-- The natural representation has no underflow, including depth one. -/
theorem natural_gap (odd : Odd p) (ho : 2 < p) (hs : 1 ≤ s) (r : ℕ) :
    2 * ((↑(directions p (r+s) * lags p s):ℤ) - target p r s) =
      ↑(p^r * (p^(s-1)-1) * ((p-1)*(p^(s-1)-1)-4) : ℕ) := by
  by_cases h1 : s=1
  · subst s
    rw [first ho]
    simp
  have lower : p ≤ p^(s-1) := by
    simpa using Nat.pow_le_pow_right (n:=p) (by omega) (show 1 ≤ s-1 by omega)
  have h4 : 4 ≤ (p-1)*(p^(s-1)-1) :=
    Nat.mul_le_mul (show 2 ≤ p-1 by omega) (show 2 ≤ p^(s-1)-1 by omega)
  rw [gap odd ho hs r]
  simp only [Nat.cast_mul,Nat.cast_sub h4,Nat.cast_sub (show 1 ≤ p by omega),
    Nat.cast_sub (show 1 ≤ p^(s-1) by omega),Nat.cast_one,Nat.cast_pow,Nat.cast_ofNat]

end Closed

variable {p r s : ℕ}

/-- The identity holds for any odd base above 2, independently of primality. -/
theorem target_closed_odd (odd : Odd p) (ho : 2 < p) (hs : 1 ≤ s) :
    2 * (directions p (r+s) * lags p s - target p r s) =
      p^r * (p^(s-1) - 1) * ((p-1)*(p^(s-1)-1) - 4) := by
  have h := Closed.natural_gap odd ho hs r
  omega

theorem target_closed (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s) :
    2 * (directions p (r+s) * lags p s - target p r s) =
      p^r * (p^(s-1) - 1) * ((p-1)*(p^(s-1)-1) - 4) :=
  target_closed_odd (hp.odd_of_ne_two (by omega)) ho hs

theorem target_le_full (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s) :
    target p r s ≤ directions p (r+s) * lags p s := by
  have h := Closed.natural_gap (hp.odd_of_ne_two (by omega)) ho hs r
  omega

theorem no_savings (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s) :
    directions p (r+s) * lags p s = target p r s ↔ s=1 ∨ (p=3 ∧ s=2) := by
  constructor
  · intro eq
    by_cases h1 : s=1
    · exact Or.inl h1
    right
    have lower : p ≤ p^(s-1) := by
      simpa using Nat.pow_le_pow_right (n:=p) (by omega) (show 1 ≤ s-1 by omega)
    have h := target_closed (r:=r) hp ho hs
    rw [eq,Nat.sub_self,Nat.mul_zero] at h
    have nz : p^r*(p^(s-1)-1) ≠ 0 :=
      Nat.ne_of_gt (Nat.mul_pos (Nat.pow_pos hp.pos) (by omega))
    have bound := Nat.sub_eq_zero_iff_le.mp ((Nat.mul_eq_zero.mp h.symm).resolve_left nz)
    have twice : 2 * (p^(s-1)-1) ≤ 4 :=
      le_trans (Nat.mul_le_mul_right _ (show 2 ≤ p-1 by omega)) bound
    have le : p^(s-1) ≤ p^1 := by rw [pow_one];omega
    have stop := (Nat.pow_le_pow_iff_right hp.one_lt).mp le
    exact ⟨by omega,by omega⟩
  · rintro (rfl|⟨rfl,rfl⟩)
    · exact (Closed.first ho _).symm
    · have h := Closed.natural_gap (hp.odd_of_ne_two (by omega)) ho hs r
      norm_num at h
      omega

private theorem direction_factor (p r : ℕ) (hs : 1 ≤ s) :
    (directions p (r+s):ℤ)=((p:ℤ)+1)*(p:ℤ)^r*(p:ℤ)^(s-1) := by
  unfold directions
  rw [show r+s-1=r+(s-1) by omega]
  push_cast
  rw [pow_add,←mul_assoc]

private theorem two_full (odd : Odd p) (r : ℕ) (hs : 1 ≤ s) :
    (2:ℤ)*↑(directions p (r+s)*lags p s)=
      ((p:ℤ)+1)*((p:ℤ)-1)*(p:ℤ)^r*((p:ℤ)^(s-1))^2 := by
  have half : 2 * (↑((p-1)/2):ℤ) = (p:ℤ) - 1 := by
    have h := Nat.odd_iff.mp odd
    omega
  rw [Nat.cast_mul,direction_factor _ _ hs,lags,ite_eq_right (by omega),
     Nat.cast_mul,Nat.cast_pow]
  linear_combination ((p:ℤ)+1)*(p:ℤ)^r*((p:ℤ)^(s-1))^2 * half

/-- An alternative division-free formula for the dimension. -/
theorem rank_closed (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s) :
    2*target p r s+p^r*(p+3) =
      2*directions p (r+s)+p^r*(p-1)*p^(2*s-1) := by
  have odd := hp.odd_of_ne_two (by omega)
  have E := Closed.gap odd ho hs r
  rw [mul_sub,two_full odd r hs] at E
  rw [show 2*s-1=(s-1)*2+1 by omega,pow_succ,pow_mul]
  zify
  rw [direction_factor _ _ hs,Nat.cast_sub (by omega : 1 ≤ p)]
  norm_num
  linear_combination -E

/-- Even with arbitrarily many digits, the recoverable fraction is below 1/(p+1). -/
theorem saving_cap (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s) :
    (p+1)*(directions p (r+s)*lags p s-target p r s) < directions p (r+s)*lags p s := by
  have odd := hp.odd_of_ne_two (by omega)
  have E := Closed.gap odd ho hs r
  have H := target_le_full (r:=r) hp ho hs
  have lb : (1:ℤ) ≤ (p:ℤ)^(s-1) := one_le_pow₀ (by omega)
  have pos : 0 < 2*((p:ℤ)+1)*(p:ℤ)^(s-1)-((p:ℤ)+3) := by
    have aux := mul_le_mul_of_nonneg_left lb (show (0:ℤ) ≤ 2*((p:ℤ)+1) by omega)
    omega
  have cmp : (0:ℤ) < ((p:ℤ)+1)*(p:ℤ)^r*(2*((p:ℤ)+1)*(p:ℤ)^(s-1)-((p:ℤ)+3)) :=
    mul_pos (mul_pos (by omega) (pow_pos (by omega) _)) pos
  have F := two_full odd r hs
  have eq : 2*↑(directions p (r+s)*lags p s) -
      2*((p:ℤ)+1)*(↑(directions p (r+s)*lags p s)-(target p r s:ℤ)) =
      ((p:ℤ)+1)*(p:ℤ)^r*(2*((p:ℤ)+1)*(p:ℤ)^(s-1)-((p:ℤ)+3)) := by
    linear_combination F - ((p:ℤ)+1)*E
  rw [←eq, mul_assoc (2:ℤ)] at cmp
  exact_mod_cast (show ((p:ℤ)+1)*((↑(directions p (r+s)*lags p s):ℤ)-target p r s) <
    ↑(directions p (r+s)*lags p s) by omega)

/-- The oddness condition cannot be dropped from the purely numerical identity. -/
theorem even_counterexample :
    2 * (directions 4 (0+2) * lags 4 2 - target 4 0 2) = 0 ∧
    (4:ℕ)^0 * (4^(2-1)-1) * ((4-1)*(4^(2-1)-1)-4) = 15 := by decide

#print axioms target_closed_odd
#print axioms target_closed
#print axioms target_le_full
#print axioms no_savings
#print axioms rank_closed
#print axioms saving_cap
#print axioms even_counterexample
end PPR
