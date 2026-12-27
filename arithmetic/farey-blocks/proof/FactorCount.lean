import Three

/-!
Count ordered factorizations over a prime-power residue ring by
partitioning the first factor into units and multiples of p. For a
target divisible by p the second class reduces to the smaller ring,
with p independent lifts of the second factor.
-/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits Finset
open scoped Fin.CommRing

variable {n : ℕ} [NeZero n]

private def rows (z b : Fin n) : ℕ :=
  ∑ c : Fin n, if b*c = z then 1 else 0

omit [NeZero n] in
private theorem row_sum (z : Fin n) : productCount z = ∑ b, rows z b := by
  unfold productCount FactorPairs
  rw [Fintype.card_subtype,card_filter,Fintype.sum_prod_type]
  rfl

private theorem unit_rows (z : Fin n) :
    ∑ b : {b : Fin n // IsUnit b}, rows z b.val = n.totient := by
  have h (b : {b : Fin n // IsUnit b}) : rows z b.val = 1 := by
    have u := b.property
    have he (c : Fin n) : b.val * c = z ↔ c = ↑u.unit⁻¹ * z := by
      have hu : b.val * (↑u.unit⁻¹ * z) = z := Units.mul_inv_cancel_left u.unit z
      constructor
      · intro h
        exact u.mul_left_cancel (h.trans hu.symm)
      · rintro rfl
        exact hu
    simp [rows,he]
  have e : {b : Fin n // IsUnit b} ≃ (Fin n)ˣ :=
    ⟨fun b => b.property.unit, fun u => ⟨u,u.isUnit⟩,
      fun _ => Subtype.ext rfl, fun _ => Units.ext rfl⟩
  simp_rw [h]
  rw [sum_const,card_univ,Fintype.card_congr e,unit_card,smul_eq_mul,mul_one]

variable {p : ℕ} [NeZero p]

private theorem unit_iff (hp : p.Prime) (e : ℕ) (x : Fin (p^(e+1))) :
    IsUnit x ↔ ¬ p ∣ x.val := by
  simpa only [Fin.cast_val_eq_self] using prime_power_unit hp (Nat.succ_pos e) x.val

private def lowerDigit (hp : p.Prime) (e : ℕ) (x : Fin (p^(e+1))) : Fin (p^e) :=
  ⟨x.val / p, by rw [Nat.div_lt_iff_lt_mul hp.pos,← pow_succ]; exact x.isLt⟩

private def multiples (hp : p.Prime) (e : ℕ) :
    Fin (p^e) ≃ {b : Fin (p^(e+1)) // ¬ IsUnit b} where
  toFun i := ⟨⟨p*i.val,by rw [pow_succ']; exact Nat.mul_lt_mul_of_pos_left i.isLt hp.pos⟩,
    by rw [unit_iff hp,not_not]; exact dvd_mul_right p i.val⟩
  invFun b := lowerDigit hp e b.val
  left_inv i := Fin.ext (Nat.mul_div_cancel_left i.val hp.pos)
  right_inv b := Subtype.ext (Fin.ext (Nat.mul_div_cancel'
    (not_not.mp (mt (unit_iff hp e b.val).mpr b.property))))

omit [NeZero p] in
private def lifts (p e : ℕ) : Fin p × Fin (p^e) ≃ Fin (p^(e+1)) :=
  finProdFinEquiv.trans (Fin.castOrderIso (pow_succ' p e).symm).toEquiv

private theorem reduce_hit (hp : p.Prime) (e : ℕ) (z : Fin (p^(e+1))) (hz : p ∣ z.val)
    (b : Fin (p^e)) (j : Fin p) (c : Fin (p^e)) :
    (multiples hp e b).val * lifts p e (j,c) = z ↔ b*c = lowerDigit hp e z := by
  rw [Fin.ext_iff,Fin.val_mul,Fin.ext_iff,Fin.val_mul]
  change (p*b.val)*(c.val+p^e*j.val) % (p^(e+1)) = z.val ↔
    b.val*c.val % p^e = z.val/p
  conv_lhs => lhs; rhs; rw [pow_succ']
  rw [mul_assoc,Nat.mul_mod_mul_left,mul_add,
    ← mul_assoc b.val (p^e),mul_comm b.val (p^e),mul_assoc (p^e),
    Nat.add_mul_mod_self_left]
  rw [← Nat.mul_right_inj hp.ne_zero (b:=b.val*c.val % p^e) (c:=z.val/p),
    Nat.mul_div_cancel' hz]

private theorem reduce_row (hp : p.Prime) (e : ℕ) (z : Fin (p^(e+1))) (hz : p ∣ z.val)
    (b : Fin (p^e)) :
    rows z (multiples hp e b).val = p * rows (lowerDigit hp e z) b := by
  unfold rows
  rw [← Equiv.sum_comp (lifts p e),Fintype.sum_prod_type]
  simp only [reduce_hit hp e z hz,sum_const,card_univ,Fintype.card_fin,smul_eq_mul]

private theorem product_count_step (hp : p.Prime) (e : ℕ) (z : Fin (p^(e+1))) (hz : p ∣ z.val) :
    productCount z = (p^(e+1)).totient + p * productCount (lowerDigit hp e z) := by
  rw [row_sum,← Fintype.sum_subtype_add_sum_subtype IsUnit,unit_rows,
    ← Equiv.sum_comp (multiples hp e),row_sum,Finset.mul_sum]
  exact congrArg (_ + ·) (sum_congr rfl fun b _ => reduce_row hp e z hz b)

omit [NeZero p] in
private theorem totient_shift (hp : p.Prime) (e : ℕ) (he : 0 < e) :
    p * (p^e).totient = (p^(e+1)).totient := by
  rw [Nat.totient_prime_pow hp he,Nat.totient_prime_pow_succ hp e,
    ← mul_assoc,mul_comm p (p^(e-1)),Nat.pow_pred_mul he]

private theorem product_count_all (hp : p.Prime) (e : ℕ) (z : Fin (p^e)) :
    productCount z =
      (∑ k ∈ range e, if p^k ∣ z.val then (p^e).totient else 0) +
        (if z=0 then p^e else 0) := by
  induction e with
  | zero =>
    have h : Subsingleton (Fin (p^0)) := by rw [pow_zero]; infer_instance
    rw [product_unit z (isUnit_of_subsingleton z),ite_eq_left (Subsingleton.elim z 0)]
    simp
  | succ e ih =>
    rw [sum_range_succ',pow_zero,ite_eq_left (one_dvd _)]
    by_cases hz : p ∣ z.val
    · have hs :
          (∑ k ∈ range e, if p^(k+1) ∣ z.val then (p^(e+1)).totient else 0) =
          p * ∑ k ∈ range e, if p^k ∣ (lowerDigit hp e z).val then (p^e).totient else 0 := by
        rw [Finset.mul_sum]
        refine sum_congr rfl fun k hk => ?_
        have hv : p^k ∣ (lowerDigit hp e z).val ↔ p^(k+1) ∣ z.val := by
          rw [pow_succ']
          exact Nat.dvd_div_iff_mul_dvd hz
        simp only [hv]
        split
        · exact (totient_shift hp e (Nat.zero_le k |>.trans_lt (mem_range.mp hk))).symm
        · exact (mul_zero _).symm
      have hz' : lowerDigit hp e z = 0 ↔ z = 0 := by
        rw [Fin.ext_iff,Fin.ext_iff,Fin.val_zero,Fin.val_zero]
        change z.val / p = 0 ↔ z.val = 0
        rw [← Nat.mul_right_inj hp.ne_zero (b:=z.val / p) (c:=0),Nat.mul_div_cancel' hz,mul_zero]
      rw [product_count_step hp e z hz,ih,hs,mul_add]
      simp only [hz']
      have ht : p * (if z = 0 then p^e else 0) = if z = 0 then p^(e+1) else 0 := by
        split
        · exact (pow_succ' p e).symm
        · exact mul_zero _
      rw [ht,← add_assoc,add_comm (p^(e+1)).totient]
    · have h0 : z ≠ 0 := by
        rintro rfl
        exact hz (dvd_zero p)
      have hn (k : ℕ) : ¬p^(k+1) ∣ z.val :=
        fun hd => hz (dvd_trans (dvd_pow_self p (Nat.succ_ne_zero k)) hd)
      rw [product_unit z ((unit_iff hp e z).mpr hz)]
      simp only [hn,ite_false,sum_const_zero,zero_add,ite_eq_right h0,add_zero]

theorem product_count_pow {e : ℕ} (hp : p.Prime) (_he : 0 < e) (z : Fin (p^e)) :
    productCount z =
      (∑ k ∈ range e, if p^k ∣ z.val then (p^e).totient else 0) +
        (if z=0 then p^e else 0) :=
  product_count_all hp e z

end FareyProfile
#print axioms FareyProfile.product_count_pow
