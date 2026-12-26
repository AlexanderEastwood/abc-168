import Types

/-!
The normal is a primitive pair of residues modulo p^(r+s). Its first unit
coordinate selects a projective chart. The inverse pivot determines the
normalized lag, with the sign fixed by the lowest nonzero residue.
-/
namespace PPR
variable {p r s : ℕ} [NeZero p]

private theorem unit_residue (hp : p.Prime) (hs : 1 ≤ s) (a : RingN p r s) :
    IsUnit a ↔ a.val % p ≠ 0 := by
  have h := ZMod.isUnit_iff_coprime a.val (p^(r+s))
  rw [ZMod.natCast_zmod_val] at h
  rw [h, Nat.coprime_pow_right_iff (by omega), Nat.coprime_comm,
    hp.coprime_iff_not_dvd, Nat.dvd_iff_mod_eq_zero]

private theorem slope_tail_bound (hs : 1 ≤ s) (a : RingN p r s) :
    a.val / p^(r+1) < p^(s-1) := by
  apply Nat.div_lt_of_lt_mul
  rw [← pow_add, show r+1+(s-1)=r+s by omega]
  exact a.val_lt

private theorem split_first (hs : 1 ≤ s) (a : RingN p r s) :
    ∃ (i : Fin (p^(r+1))) (l : Fin (p^(s-1))),
      (↑(slope (p:=p) (r:=r) (s:=s) (.inl i,l)) : RingN p r s) = a := by
  refine ⟨⟨a.val % p^(r+1),Nat.mod_lt _ (pow_pos (NeZero.pos p) _)⟩,
    ⟨a.val / p^(r+1), slope_tail_bound hs a⟩, ?_⟩
  simp only [slope, Nat.mod_add_div, ZMod.natCast_zmod_val]

private theorem split_second (hp : p.Prime) (hs : 1 ≤ s) (a : RingN p r s)
    (h : ¬IsUnit a) :
    ∃ (i : Fin (p^r)) (l : Fin (p^(s-1))),
      (↑(slope (p:=p) (r:=r) (s:=s) (.inr i,l)) : RingN p r s) = a := by
  rw [unit_residue hp hs, not_not] at h
  have hd : p ∣ a.val % p^(r+1) := by
    rw [Nat.dvd_iff_mod_eq_zero, Nat.mod_mod_of_dvd _ (dvd_pow_self p (Nat.succ_ne_zero r))]
    exact h
  have ht : a.val % p^(r+1) / p < p^r := by
    rw [Nat.div_lt_iff_lt_mul hp.pos, ← pow_succ]
    exact Nat.mod_lt _ (pow_pos (NeZero.pos p) _)
  refine ⟨⟨_,ht⟩,⟨a.val / p^(r+1),slope_tail_bound hs a⟩, ?_⟩
  simp only [slope, Nat.mul_div_cancel' hd, Nat.mod_add_div, ZMod.natCast_zmod_val]

private theorem normal_charts (hp : p.Prime) (hs : 1 ≤ s) (v : Grid p r s)
    (h : IsUnit v.1 ∨ IsUnit v.2) :
    ∃ (d : Dir p r s) (u : (RingN p r s)ˣ),
      ∀ z : Grid p r s, v.1*z.1+v.2*z.2=(u:RingN p r s)*dot d z := by
  rcases v with ⟨x,y⟩
  change IsUnit x ∨ IsUnit y at h
  by_cases hx : IsUnit x
  · obtain ⟨u,rfl⟩ := hx
    obtain ⟨i,l,hi⟩ := split_first hs ((↑u⁻¹ : RingN p r s)*y)
    refine ⟨(.inl i,l),u,?_⟩
    intro z
    simp only [dot,hi,mul_add, ← mul_assoc, Units.mul_inv, one_mul]
  · obtain ⟨u,rfl⟩ := h.resolve_left hx
    have hn : ¬IsUnit ((↑u⁻¹ : RingN p r s)*x) := by
      intro he
      exact hx (by simpa using u.isUnit.mul he)
    obtain ⟨i,l,hi⟩ := split_second hp hs ((↑u⁻¹ : RingN p r s)*x) hn
    refine ⟨(.inr i,l),u,?_⟩
    intro z
    simp only [dot,hi,mul_add, ← mul_assoc, Units.mul_inv, one_mul]
    exact add_comm _ _

private theorem small_digit (hp : p.Prime) (hs : 1 ≤ s) (a : RingN p r s)
    (pos : 0 < a.val % p) (small : a.val % p ≤ (p-1)/2) :
    ∃ b : Lag p s, (↑(shift r b) : RingN p r s) = a * (p:RingN p r s)^r := by
  have hps : p ∣ p^s := dvd_pow_self p (by omega)
  let b : Fin ((p-1)/2) := ⟨a.val % p - 1,by omega⟩
  have hlt : a.val % p^s / p < p^(s-1) := by
    rw [Nat.div_lt_iff_lt_mul hp.pos, ← pow_succ, Nat.sub_add_cancel hs]
    exact Nat.mod_lt _ (pow_pos (NeZero.pos p) _)
  let j : Fin (p^(s-1)) := ⟨_,hlt⟩
  have hd : b.val + 1 + p*j.val = a.val % p^s := by
    have he := Nat.mod_add_div (a.val % p^s) p
    rw [Nat.mod_mod_of_dvd _ hps] at he
    change a.val % p - 1 + 1 + p * (a.val % p^s / p) = _
    rw [Nat.sub_add_cancel pos]
    exact he
  refine ⟨(b,j), ?_⟩
  have decomp : p^r * (a.val % p^s) + p^(r+s)*(a.val / p^s) = p^r*a.val := by
    generalize a.val = y
    rw [pow_add, mul_assoc, ← mul_add, Nat.mod_add_div]
  have eq := congrArg (fun n : ℕ => (n:RingN p r s)) decomp
  simp only [Nat.cast_add, Nat.cast_mul (p^(r+s)), ZMod.natCast_self, zero_mul, add_zero] at eq
  change (↑(p^r*(b.val + 1 + p*j.val)) : RingN p r s) = _
  rw [hd,eq,Nat.cast_mul,Nat.cast_pow,ZMod.natCast_zmod_val,mul_comm]

private theorem neg_digit (hp : p.Prime) (hs : 1 ≤ s) (a : RingN p r s) (h : IsUnit a) :
    (-a).val % p = p - a.val % p := by
  let f : RingN p r s →+* ZMod p := ZMod.castHom (dvd_pow_self p (by omega)) (ZMod p)
  have castval (x : RingN p r s) : (f x).val = x.val % p := by
    calc
      (f x).val = (f (x.val : RingN p r s)).val := by rw [ZMod.natCast_zmod_val]
      _ = _ := by rw [map_natCast, ZMod.val_natCast]
  have hn := (unit_residue hp hs a).mp h
  have : NeZero (f a) := ⟨by intro he; rw [← castval, he, ZMod.val_zero] at hn; exact hn rfl⟩
  rw [← castval (-a), map_neg, ZMod.val_neg_of_ne_zero, castval]

private theorem lag_representative (hp : p.Prime) (hp2 : 2 < p) (hs : 1 ≤ s)
    (u : (RingN p r s)ˣ) :
    ∃ b : Lag p s, (u:RingN p r s) * ↑(shift r b) = (p:RingN p r s)^r ∨
      (u:RingN p r s) * ↑(shift r b) = -(p:RingN p r s)^r := by
  let a : RingN p r s := ↑u⁻¹
  have hu : IsUnit a := u⁻¹.isUnit
  have hn := (unit_residue hp hs a).mp hu
  by_cases hlo : a.val % p ≤ (p-1)/2
  · obtain ⟨b,hb⟩ := small_digit hp hs a (by omega) hlo
    exact ⟨b,.inl (by rw [hb]; exact u.mul_inv_cancel_left _)⟩
  · obtain ⟨m,hm⟩ := hp.odd_of_ne_two (by omega)
    have hc := neg_digit hp hs a hu
    have ht := Nat.mod_lt a.val hp.pos
    obtain ⟨b,hb⟩ := small_digit hp hs (-a) (by omega) (by omega)
    refine ⟨b,.inr ?_⟩
    rw [hb,neg_mul,mul_neg]
    exact congrArg Neg.neg (u.mul_inv_cancel_left _)


/-- A primitive normal produces a normalized key after scaling the bin labels.
The lag is allowed to reverse sign. -/
theorem normal_of_primitive (hp : p.Prime) (hp2 : 2 < p) (hs : 1 ≤ s)
    (v : Grid p r s) (h : IsUnit v.1 ∨ IsUnit v.2) :
    ∃ (i : Key p r s) (u : (RingN p r s)ˣ),
      (∀ z : Grid p r s, v.1*z.1+v.2*z.2=(u:RingN p r s)*dot i.1 z) ∧
      ((u:RingN p r s)*↑(shift r i.2)=(p:RingN p r s)^r ∨
       (u:RingN p r s)*↑(shift r i.2)= -(p:RingN p r s)^r) := by
  obtain ⟨d,u,hd⟩ := normal_charts hp hs v h
  obtain ⟨b,hb⟩ := lag_representative hp hp2 hs u
  exact ⟨(d,b),u,hd,hb⟩

omit [NeZero p] in
private theorem unit_for_shift (hp : p.Prime) (hs : 1 ≤ s) (b : Lag p s) :
    ∃ u : (RingN p r s)ˣ, (u:RingN p r s)*↑(shift r b)=(p:RingN p r s)^r := by
  let t : ℕ := b.1.val+1+p*b.2.val
  have ht : IsUnit (t : RingN p r s) := by
    rw [ZMod.isUnit_iff_coprime, Nat.coprime_pow_right_iff (by omega),
      Nat.coprime_comm, hp.coprime_iff_not_dvd, Nat.dvd_iff_mod_eq_zero]
    have hb := b.1.isLt
    dsimp [t]
    rw [Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt (by omega : b.1.val+1 < p)]
    omega
  obtain ⟨a,ha⟩ := ht
  refine ⟨a⁻¹,?_⟩
  change (↑a⁻¹ : RingN p r s) * ↑(p^r*t) = _
  rw [Nat.cast_mul, ← ha, Nat.cast_pow, mul_comm _ (↑a : RingN p r s),
    Units.inv_mul_cancel_left]

omit [NeZero p] in
/-- Every normalized key is realized by a primitive normal with the original lag. -/
theorem primitive_of_normal (hp : p.Prime) (_hp2 : 2 < p) (hs : 1 ≤ s)
    (i : Key p r s) :
    ∃ (v : Grid p r s) (u : (RingN p r s)ˣ), (IsUnit v.1 ∨ IsUnit v.2) ∧
      (∀ z : Grid p r s, v.1*z.1+v.2*z.2=(u:RingN p r s)*dot i.1 z) ∧
      (u:RingN p r s)*↑(shift r i.2)=(p:RingN p r s)^r := by
  rcases i with ⟨⟨d,l⟩,b⟩
  obtain ⟨u,hu⟩ := unit_for_shift (r:=r) hp hs b
  cases d with
  | inl a =>
    let m := (↑(slope (p:=p) (r:=r) (s:=s) (.inl a,l)) : RingN p r s)
    refine ⟨(↑u,↑u*m),u,.inl u.isUnit,?_,hu⟩
    intro z
    change (u:RingN p r s)*z.1+↑u*m*z.2 = ↑u*(z.1+m*z.2)
    rw [mul_add,mul_assoc]
  | inr a =>
    let m := (↑(slope (p:=p) (r:=r) (s:=s) (.inr a,l)) : RingN p r s)
    refine ⟨(↑u*m,↑u),u,.inr u.isUnit,?_,hu⟩
    intro z
    change (u:RingN p r s)*m*z.1+↑u*z.2 = ↑u*(z.2+m*z.1)
    rw [mul_add,mul_assoc,add_comm]

end PPR
