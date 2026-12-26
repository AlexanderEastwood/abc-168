import ChartDefs

/-!
# Pairwise intersections of modular projection fibers

For every positive modulus the modular multiplication fibers are counted
by one gcd. The change of variables uses a Bézout identity.
Real-valued indicators give exactly the coefficients needed by the Gram sum.
-/

namespace CR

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



/-- The fiber coordinate paired with a Bézout section. -/
def coordinate {a b x y : ZMod n} (bez : x*a+y*b=1) :
    ZMod n × ZMod n ≃ ZMod n × ZMod n where
  toFun z := (x*z.1-b*z.2,y*z.1+a*z.2)
  invFun z := (a*z.1+b*z.2,x*z.2-y*z.1)
  left_inv z := by
    apply Prod.ext <;> dsimp
    · linear_combination z.1 * bez
    · linear_combination z.2 * bez
  right_inv z := by
    apply Prod.ext <;> dsimp
    · linear_combination z.1 * bez
    · linear_combination z.2 * bez

/-- Two prescribed levels, with the first normal primitive. The second
normal and both level values are unrestricted. -/
theorem fiber_bezout {a b x y : ZMod n} (bez : x*a+y*b=1) (c d h k : ZMod n) :
    (∑ z : ZMod n × ZMod n,
      (if a*z.1+b*z.2=h then (1:ℝ) else 0)*(if c*z.1+d*z.2=k then (1:ℝ) else 0)) =
    if n.gcd (a*d-b*c).val ∣ (k-(x*c+y*d)*h).val
    then (n.gcd (a*d-b*c).val : ℝ) else 0 := by
  rw [← Equiv.sum_comp (coordinate bez), Fintype.sum_prod_type,
    Fintype.sum_eq_single h, ← mul_fiber]
  · apply Finset.sum_congr rfl
    intro j _
    have eq : a*(x*h-b*j)+b*(y*h+a*j)=h := by linear_combination h * bez
    have eq' : c*(x*h-b*j)+d*(y*h+a*j)=k ↔ (a*d-b*c)*j=k-(x*c+y*d)*h := by
      rw [eq_sub_iff_add_eq, show (a*d-b*c)*j+(x*c+y*d)*h = c*(x*h-b*j)+d*(y*h+a*j) by ring]
    simp only [coordinate,Equiv.coe_fn_mk,eq,eq',ite_true,one_mul]
  · intro u hu
    have eq (j : ZMod n) : a*(x*u-b*j)+b*(y*u+a*j)=u := by linear_combination u * bez
    simp [coordinate,eq,hu]

/-- The consistency test may equivalently be made on each coordinate
after reduction modulo the determinant gcd. -/
theorem fiber_test {a b x y : ZMod n} (bez : x*a+y*b=1) (c d h k : ZMod n) :
    n.gcd (a*d-b*c).val ∣ (k-(x*c+y*d)*h).val ↔
    n.gcd (a*d-b*c).val ∣ (k*a-h*c).val ∧ n.gcd (a*d-b*c).val ∣ (k*b-h*d).val := by
  simp only [← mul_solvable_iff]
  constructor
  · rintro ⟨j,hj⟩
    constructor
    · refine ⟨a*j+y*h, ?_⟩
      linear_combination a*hj - c*h*bez
    · refine ⟨b*j-x*h, ?_⟩
      linear_combination b*hj - d*h*bez
  · rintro ⟨⟨i,hi⟩,⟨j,hj⟩⟩
    refine ⟨x*i+y*j, ?_⟩
    linear_combination x*hi+y*hj+k*bez

/-- Intrinsic intersection count valid for all moduli. -/
theorem fiber_primitive {a b : ZMod n} (prim : IsCoprime a b) (c d h k : ZMod n) :
    (∑ z : ZMod n × ZMod n,
      (if a*z.1+b*z.2=h then (1:ℝ) else 0)*(if c*z.1+d*z.2=k then (1:ℝ) else 0)) =
    if n.gcd (a*d-b*c).val ∣ (k*a-h*c).val ∧ n.gcd (a*d-b*c).val ∣ (k*b-h*d).val
    then (n.gcd (a*d-b*c).val : ℝ) else 0 := by
  obtain ⟨x,y,bez⟩ := prim
  simp only [fiber_bezout bez, fiber_test bez]

theorem intersect {v : Grid n} (hv : Primitive v) (w : Grid n) (h k : ZMod n) :
    (∑ z, hit h (dot v z) * hit k (dot w z)) =
    if n.gcd (det v w).val ∣ (k*v.1-h*w.1).val ∧ n.gcd (det v w).val ∣ (k*v.2-h*w.2).val
    then (n.gcd (det v w).val : ℝ) else 0 :=
  fiber_primitive hv w.1 w.2 h k

theorem det_iff {v w : Grid n} (hv : Primitive v) (hw : Primitive w) :
    det v w = 0 ↔ ∃ u : (ZMod n)ˣ, w = (u.val*v.1,u.val*v.2) := by
  constructor
  · obtain ⟨x,y,bez⟩ := hv
    obtain ⟨a,b,bez'⟩ := hw
    intro h
    unfold det at h
    let t := x*w.1+y*w.2
    have hx : w.1=t*v.1 := by unfold t; linear_combination -w.1*bez - y*h
    have hy : w.2=t*v.2 := by unfold t; linear_combination -w.2*bez + x*h
    have hu : IsUnit t := by
      apply IsUnit.of_mul_eq_one (a*v.1+b*v.2)
      rw [hx,hy] at bez'
      linear_combination bez'
    exact ⟨hu.unit,Prod.ext hx hy⟩
  · rintro ⟨u,rfl⟩
    simp only [det]
    ring

theorem isolate_zero (v : Grid n) :
    ∃ f : Grid n → ℝ, ∀ w : Grid n, (∑ z, Z w z * f z) = if det v w = 0 then 1 else 0 := by
  refine ⟨fun z => if z = (-v.2,v.1) then 1 else 0, fun w => ?_⟩
  have hz : dot w (-v.2,v.1) = det v w := by simp only [dot,det]; ring
  simp [mul_ite,Z,hit,hz]

end CR
