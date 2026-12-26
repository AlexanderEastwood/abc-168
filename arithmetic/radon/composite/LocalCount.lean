import Bank
import PrimeFiber

/-!
Bézout coordinates turn the determinant into the second coordinate.
At positive determinant depth the first coordinate must be a unit.
At positive congruence depth it must equal one modulo the prescribed power.
-/
namespace CR
open Finset
variable {p n j k : ℕ} [NeZero p]

theorem count_multiples (hkn : k ≤ n) :
    (∑ y : ZMod (p^n), if p^k ∣ y.val then (1:ℝ) else 0) = (p:ℝ)^(n-k) := by
  let c : ZMod (p^n) := ↑(p^(n-k) : ℕ)
  have h : (p^n).gcd c.val = p^(n-k) := by
    dsimp [c]
    rw [ZMod.val_natCast, Nat.gcd_comm, ← Nat.gcd_rec]
    exact Nat.gcd_eq_right (pow_dvd_pow p (Nat.sub_le _ _))
  have per : p^n / p^(n-k) = p^k :=
    Nat.div_eq_of_eq_mul_right (pow_pos (NeZero.pos _) _) (Nat.pow_sub_mul_pow p hkn).symm
  have z := kernel_count c
  simp only [mul_zero_iff_period, h, per, Nat.cast_pow] at z
  exact z

private theorem div_red {d m : ℕ} [NeZero m] (hd : d ∣ m) (x : ZMod m) :
    d ∣ x.val ↔ ZMod.castHom hd (ZMod d) x = 0 := by
  rw [← ZMod.natCast_eq_zero_iff, ← map_natCast (ZMod.castHom hd (ZMod d)),
      ZMod.natCast_zmod_val]

private theorem unit_iff_nondiv (hp : p.Prime) (hn : 1 ≤ n) (x : ZMod (p^n)) :
    IsUnit x ↔ ¬p ∣ x.val := by
  have h := ZMod.isUnit_iff_coprime x.val (p^n)
  rw [ZMod.natCast_zmod_val, Nat.coprime_pow_right_iff hn, Nat.coprime_comm,
      hp.coprime_iff_not_dvd] at h
  exact h

theorem primitive_nondiv (hp : p.Prime) (hn : 1 ≤ n) (u t : ZMod (p^n)) :
    Primitive (u,t) ↔ ¬p ∣ u.val ∨ ¬p ∣ t.val := by
  constructor
  · intro h
    by_contra! e
    have hd : p ∣ p^n := dvd_pow_self p (by omega)
    have : Fact p.Prime := ⟨hp⟩
    obtain ⟨a,b,hab⟩ := h
    change a*u+b*t=1 at hab
    have z := congrArg (ZMod.castHom hd (ZMod p)) hab
    simp only [map_add, map_mul, map_one, (div_red hd u).mp e.1,
      (div_red hd t).mp e.2, mul_zero, zero_add] at z
    exact zero_ne_one z
  · rintro (h | h)
    · obtain ⟨a,ha⟩ := ((unit_iff_nondiv hp hn u).mpr h).exists_left_inv
      exact ⟨a,0,by simpa using ha⟩
    · obtain ⟨b,hb⟩ := ((unit_iff_nondiv hp hn t).mpr h).exists_left_inv
      exact ⟨0,b,by simpa using hb⟩

private theorem coord_primitive {m : ℕ} {a b x y : ZMod m}
    (bez : a*x+b*y=1) (u t : ZMod m) :
    Primitive (coordinate bez (u,t)) ↔ Primitive (u,t) := by
  change IsCoprime (a*u-y*t) (b*u+x*t) ↔ IsCoprime u t
  constructor
  · rintro ⟨i,l,h⟩
    exact ⟨i*a+l*b, l*x-i*y,by linear_combination h⟩
  · rintro ⟨i,l,h⟩
    exact ⟨i*x-l*b, i*y+l*a,by linear_combination (i*u+l*t)*bez + h⟩

private theorem coord_congr {m d : ℕ} [NeZero m] {a b x y u t : ZMod m}
    (bez : a*x+b*y=1) (hd : d ∣ m) (ht : d ∣ t.val) :
    d ∣ (a - (coordinate bez (u,t)).1).val ∧
    d ∣ (b - (coordinate bez (u,t)).2).val ↔ d ∣ (1-u).val := by
  let r := ZMod.castHom hd (ZMod d)
  have h : r t = 0 := (div_red hd t).mp ht
  have s := congrArg r bez
  simp only [map_add,map_mul,map_one] at s
  simp only [div_red hd, coordinate, Equiv.coe_fn_mk, map_sub, map_add,
    map_mul, map_one, show ZMod.castHom hd (ZMod d) t = 0 from h, mul_zero, sub_zero,
    add_zero, sub_eq_zero]
  constructor
  · rintro ⟨ha,hb⟩
    change r a = r a * r u at ha
    change r b = r b * r u at hb
    change 1 = r u
    linear_combination r x * ha + r y * hb - (1-r u) * s
  · intro hu
    rw [←hu,mul_one,mul_one]
    exact ⟨rfl,rfl⟩

private theorem normal_sum {m : ℕ} [NeZero m] (F : Grid m → ℝ) :
    (∑ w : Normal m, F w.val) = ∑ w : Grid m, if Primitive w then F w else 0 := by
  rw [← Finset.sum_filter]
  exact (Finset.sum_subtype _ (by simp) _).symm

private theorem unit_count (hp : p.Prime) (hn : 1 ≤ n) :
    (∑ u : ZMod (p^n), if ¬p ∣ u.val then (1:ℝ) else 0) = ((p^n).totient:ℝ) := by
  have decomp (u : ZMod (p^n)) :
      (if ¬p ∣ u.val then (1:ℝ) else 0) = 1 - (if p ∣ u.val then 1 else 0) := by
    by_cases h : p ∣ u.val <;> simp [h]
  have cnt := count_multiples (p:=p) hn
  rw [pow_one] at cnt
  simp_rw [decomp]
  rw [Finset.sum_sub_distrib,cnt,Nat.totient_prime_pow hp hn]
  have pow : (p:ℝ)^n = (p:ℝ)^(n-1)*p := by
    rw [←pow_succ, Nat.sub_add_cancel hn]
  simp only [sum_const,card_univ,ZMod.card,nsmul_eq_mul,mul_one,Nat.cast_mul,
    Nat.cast_pow,Nat.cast_sub hp.one_lt.le,Nat.cast_one,pow]
  ring

theorem normal_total (hp : p.Prime) (hn : 1 ≤ n) :
    (∑ _w : Normal (p^n), (1:ℝ)) = ((p:ℝ)^2-1)*(p:ℝ)^(2*n-2) := by
  have decomp (u t : ZMod (p^n)) :
      (if Primitive (u,t) then (1:ℝ) else 0) = 1 -
        (if p ∣ u.val then 1 else 0)*(if p ∣ t.val then 1 else 0) := by
    rw [if_congr (primitive_nondiv hp hn u t) rfl rfl]
    by_cases hu : p ∣ u.val <;> by_cases ht : p ∣ t.val <;> simp [hu,ht]
  have cnt := count_multiples (p:=p) hn
  rw [pow_one] at cnt
  have pow : (p:ℝ)^n = (p:ℝ)^(n-1)*p := by
    rw [←pow_succ, Nat.sub_add_cancel hn]
  rw [normal_sum (fun _ : Grid (p^n) => 1), Fintype.sum_prod_type]
  simp_rw [decomp, Finset.sum_sub_distrib, ←Finset.mul_sum, cnt, ←Finset.sum_mul, cnt]
  rw [show 2*n-2 = (n-1)+(n-1) by omega,pow_add]
  simp only [sum_const,card_univ,ZMod.card,nsmul_eq_mul,mul_one,Nat.cast_pow,pow]
  ring

private theorem first_count (hp : p.Prime) (hn : 1 ≤ n) (hjn : j ≤ n) :
    (∑ u : ZMod (p^n), if ¬p ∣ u.val ∧ p^j ∣ (1-u).val then (1:ℝ) else 0) =
    if j=0 then ((p^n).totient:ℝ) else (p:ℝ)^(n-j) := by
  by_cases hj : j = 0
  · simpa [hj] using unit_count hp hn
  rw [ite_eq_right hj, ←count_multiples hjn]
  apply Fintype.sum_equiv (Equiv.subLeft 1)
  intro u
  change _ = if p^j ∣ (1-u).val then (1:ℝ) else 0
  apply if_congr _ rfl rfl
  refine and_iff_right_of_imp ?_
  intro h h'
  have hd : p ∣ p^n := dvd_pow_self p (by omega)
  have : Fact p.Prime := ⟨hp⟩
  have hu := (div_red hd u).mp h'
  have hu' := (div_red hd (1-u)).mp (dvd_trans (dvd_pow_self _ hj) h)
  rw [map_sub, map_one, hu, sub_zero] at hu'
  exact one_ne_zero hu'

private theorem count_eq_prod (hp : p.Prime) (hn : 1 ≤ n)
    (hk : k ≠ 0) (hjk : j ≤ k) (hkn : k ≤ n)
    {a b x y : ZMod (p^n)} (bez : a*x+b*y=1) (u t : ZMod (p^n)) :
    (if Primitive (coordinate bez (u,t)) then
      if p^k ∣ (det (a,b) (coordinate bez (u,t))).val ∧
        p^j ∣ (a - (coordinate bez (u,t)).1).val ∧
        p^j ∣ (b - (coordinate bez (u,t)).2).val then (1:ℝ) else 0 else 0) =
    (if ¬p ∣ u.val ∧ p^j ∣ (1-u).val then (1:ℝ) else 0) *
      (if p^k ∣ t.val then 1 else 0) := by
  have dt : det (a,b) (coordinate bez (u,t)) = t := by
    change a*(b*u+x*t)-b*(a*u-y*t)=t
    linear_combination t*bez
  rw [dt]
  by_cases ht : p^k ∣ t.val
  · have hd : p ∣ t.val := dvd_trans (dvd_pow_self _ hk) ht
    have eq := coord_congr (u:=u) (t:=t) bez (pow_dvd_pow p (hjk.trans hkn))
      (dvd_trans (pow_dvd_pow p hjk) ht)
    rw [if_congr (coord_primitive bez u t) rfl rfl]
    simp only [ht,true_and,ite_true,mul_one,eq,primitive_nondiv hp hn,hd,
      not_true_eq_false,or_false]
    by_cases hu : p ∣ u.val <;> simp [hu]
  · simp [ht]

theorem local_count (hp : p.Prime) (hn : 1 ≤ n)
    (hjk : j ≤ k) (hkn : k ≤ n) (v : Normal (p^n)) :
    (∑ w : Normal (p^n), if p^k ∣ (det v.val w.val).val ∧
      p^j ∣ (v.val.1-w.val.1).val ∧ p^j ∣ (v.val.2-w.val.2).val then (1:ℝ) else 0) =
    if k=0 then ((p:ℝ)^2-1)*(p:ℝ)^(2*n-2)
    else (if j=0 then ((p^n).totient:ℝ) else (p:ℝ)^(n-j)) * (p:ℝ)^(n-k) := by
  by_cases hk : k=0
  · have hj : j=0 := by omega
    simpa [hj,hk] using normal_total hp hn
  obtain ⟨⟨a,b⟩,x,y,h⟩ := v
  change x*a+y*b=1 at h
  have bez : a*x+b*y=1 := by rw [mul_comm a,mul_comm b,h]
  rw [ite_eq_right hk, normal_sum (fun w : Grid (p^n) => if p^k ∣ (det (a,b) w).val ∧
    p^j ∣ (a-w.1).val ∧ p^j ∣ (b-w.2).val then (1:ℝ) else 0),
    ← Equiv.sum_comp (coordinate bez), Fintype.sum_prod_type]
  simp_rw [count_eq_prod hp hn hk hjk hkn bez, ← Finset.mul_sum,
    ← Finset.sum_mul, count_multiples hkn, first_count hp hn (hjk.trans hkn)]

end CR
