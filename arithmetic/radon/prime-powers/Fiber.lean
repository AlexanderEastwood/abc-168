import Mathlib

/-!
# Pairwise intersections of modular projection fibers

For every positive modulus the first chart has intersection counts given
by one gcd. At modulus p^m the chart transition has unit determinant.
Real-valued indicators give exactly the coefficients needed by the Gram sum.
-/

namespace PPR

theorem gcd_power {p m n : ℕ} (hp : Nat.Prime p) (hn : n=p^m) (z : ℕ) :
    ∃ e ≤ m, n.gcd z=p^e := by
  apply (Nat.dvd_prime_pow hp).mp
  rw [←hn]
  exact Nat.gcd_dvd_left _ _

variable {n : ℕ} [NeZero n]

/-- Reduce the representatives of a modular difference at a divisor. -/
theorem dvd_val_sub_iff {d : ℕ} (hd : d ∣ n) (x y : ZMod n) :
    d ∣ (x-y).val ↔ x.val ≡ y.val [MOD d] := by
  let red : ZMod n →+* ZMod d := ZMod.castHom hd _
  have lift (z : ZMod n) : (z.val:ZMod d)=red z := by
    rw [←map_natCast red,ZMod.natCast_zmod_val]
  rw [←ZMod.natCast_eq_zero_iff,←ZMod.natCast_eq_natCast_iff,
    lift,lift,lift,map_sub,sub_eq_zero]

/-- The kernel of multiplication by c consists of multiples of its additive order. -/
theorem mul_zero_iff_period (c y : ZMod n) :
    c*y=0 ↔ n / n.gcd c.val ∣ y.val := by
  have ord := ZMod.addOrderOf_coe c.val (NeZero.ne n)
  rw [ZMod.natCast_zmod_val] at ord
  rw [←ord,addOrderOf_dvd_iff_nsmul_eq_zero,nsmul_eq_mul,ZMod.natCast_zmod_val,mul_comm]

private theorem periodic_count (g r : ℕ) (hr : 0<r) (period : g*r=n) :
    (∑ y : ZMod n, if r ∣ y.val then (1:ℝ) else 0) = (g:ℝ) := by
  let slot : Fin g → ZMod n := fun j => ↑(j.val*r)
  have slot_val (i : Fin g) : (slot i).val = i.val*r := by
    have lt := Nat.mul_lt_mul_of_pos_right i.isLt hr
    rw [period] at lt
    exact (ZMod.val_natCast _ _).trans (Nat.mod_eq_of_lt lt)
  have hit (y : ZMod n) : (if r ∣ y.val then (1:ℝ) else 0) =
      ∑ i : Fin g, if y=slot i then (1:ℝ) else 0 := by
    by_cases hd : r ∣ y.val
    · let i : Fin g := ⟨y.val/r,(Nat.div_lt_iff_lt_mul hr).mpr (by rw [period];exact y.val_lt)⟩
      have hi : y=slot i := by
        apply ZMod.val_injective
        rw [slot_val]
        exact (Nat.div_mul_cancel hd).symm
      rw [Fintype.sum_eq_single i]
      · rw [ite_eq_left hd,ite_eq_left hi]
      · intro j ne
        rw [ite_eq_right]
        intro e
        have eq := congrArg ZMod.val (e.symm.trans hi)
        rw [slot_val,slot_val] at eq
        exact ne (Fin.ext (Nat.eq_of_mul_eq_mul_right hr eq))
    · rw [ite_eq_right hd]
      symm
      apply Finset.sum_eq_zero
      intro i _
      rw [ite_eq_right]
      intro e
      rw [e,slot_val] at hd
      exact hd (Nat.dvd_mul_left _ _)
  simp_rw [hit]
  rw [Finset.sum_comm]
  simp

theorem kernel_count (c : ZMod n) :
    (∑ y : ZMod n, if c*y=0 then (1:ℝ) else 0) = (n.gcd c.val:ℝ) := by
  have nn := Nat.pos_of_ne_zero (NeZero.ne n)
  have h := Nat.gcd_dvd_left n c.val
  have pos := Nat.div_pos (Nat.le_of_dvd nn h) (Nat.gcd_pos_of_pos_left _ nn)
  simp_rw [mul_zero_iff_period]
  exact periodic_count _ _ pos (Nat.mul_div_cancel' h)

/-- The obstruction to hitting a prescribed bin is exactly the gcd. -/
theorem mul_solvable_iff (c b : ZMod n) :
    (∃ y : ZMod n, c*y=b) ↔ n.gcd c.val ∣ b.val := by
  constructor
  · rintro ⟨y,rfl⟩
    rw [ZMod.val_mul,Nat.dvd_mod_iff (Nat.gcd_dvd_left _ _)]
    exact dvd_mul_of_dvd_left (Nat.gcd_dvd_right _ _) _
  · rintro ⟨r,hr⟩
    refine ⟨c⁻¹*r,?_⟩
    rw [←mul_assoc,ZMod.mul_inv_eq_gcd,Nat.gcd_comm,←Nat.cast_mul,←hr,ZMod.natCast_zmod_val]

theorem mul_fiber (c b : ZMod n) :
    (∑ y : ZMod n, if c*y=b then (1:ℝ) else 0) =
      if n.gcd c.val ∣ b.val then (n.gcd c.val:ℝ) else 0 := by
  by_cases h : n.gcd c.val ∣ b.val
  · obtain ⟨z,hz⟩ := (mul_solvable_iff c b).mpr h
    rw [ite_eq_left h,←kernel_count]
    symm
    apply Fintype.sum_equiv (Equiv.addRight z)
    intro y
    change (if c*y=0 then (1:ℝ) else 0) = (if c*(y+z)=b then (1:ℝ) else 0)
    simp [mul_add,hz]
  · rw [ite_eq_right h]
    apply Finset.sum_eq_zero
    intro y _
    exact ite_eq_right (fun e => h ((mul_solvable_iff c b).mp ⟨y,e⟩))


private theorem first_bin (t a : ZMod n) (F : ZMod n → ZMod n → ℝ) :
    (∑ x : ZMod n, ∑ y : ZMod n, (if x+t*y=a then (1:ℝ) else 0)*F x y) =
       ∑ y : ZMod n, F (a-t*y) y := by
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro y _
  simp [←eq_sub_iff_add_eq,ite_mul]

theorem same_chart (t u a b : ZMod n) :
    (∑ x : ZMod n, ∑ y : ZMod n, (if x+t*y=a then (1:ℝ) else 0) *
      (if x+u*y=b then (1:ℝ) else 0)) =
    if n.gcd (u-t).val ∣ (b-a).val then (n.gcd (u-t).val:ℝ) else 0 := by
  rw [first_bin,←mul_fiber]
  apply Finset.sum_congr rfl
  intro y _
  have eq : a-t*y+u*y=b ↔ (u-t)*y=b-a := by
    rw [eq_sub_iff_add_eq, show (u-t)*y+a=a-t*y+u*y by ring]
  simp only [eq]

private theorem mixed_unit {p m : ℕ} (hn : n=p^m) (t u : ZMod n) :
    IsUnit (1 - (p:ZMod n)*u*t) := by
  apply IsUnit.of_mul_eq_one (∑ i ∈ Finset.range m, ((p:ZMod n)*u*t)^i)
  have nil : (p:ZMod n)^m=0 := by
    rw [←Nat.cast_pow,←hn,ZMod.natCast_self]
  rw [mul_neg_geom_sum,mul_pow,mul_pow,nil,zero_mul,zero_mul,sub_zero]

private theorem unit_count {c : ZMod n} (unit : IsUnit c) (b : ZMod n) :
    (∑ y : ZMod n, if c*y=b then (1:ℝ) else 0) = 1 := by
  have h (y : ZMod n) : c*y=b ↔ y=c⁻¹*b := by
    constructor
    · intro e
      rw [←e,←mul_assoc,ZMod.inv_mul_of_unit _ unit,one_mul]
    · rintro rfl
      rw [←mul_assoc,ZMod.mul_inv_of_unit _ unit,one_mul]
  simp [h]

theorem mixed_chart {p m : ℕ} (_hp : Nat.Prime p) (hn : n=p^m) (t u a b : ZMod n) :
    (∑ x : ZMod n, ∑ y : ZMod n, (if x+t*y=a then (1:ℝ) else 0) *
      (if (p:ZMod n)*u*x+y=b then (1:ℝ) else 0)) = 1 := by
  rw [first_bin]
  refine Eq.trans ?_ (unit_count (mixed_unit hn t u) (b-(p:ZMod n)*u*a))
  apply Finset.sum_congr rfl
  intro y _
  have eq : (p:ZMod n)*u*(a-t*y)+y=b ↔
      (1-(p:ZMod n)*u*t)*y = b-(p:ZMod n)*u*a := by
    rw [eq_sub_iff_add_eq, show (1-(p:ZMod n)*u*t)*y+(p:ZMod n)*u*a =
      (p:ZMod n)*u*(a-t*y)+y by ring]
  simp only [eq]

#print axioms gcd_power
#print axioms dvd_val_sub_iff
#print axioms same_chart
#print axioms mixed_chart
end PPR
