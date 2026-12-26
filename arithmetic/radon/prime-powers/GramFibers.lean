import GramDigits

/-!
# Fiber sizes for pairs of normalized directions

Here f is the exponent of the slope gcd. Opposite charts have f=0.
-/
namespace PPR.Gram

variable {p r s k f : ℕ} [NeZero p]

def fiber (d t : Dir p r s) (a b : RingN p r s) : ℝ :=
  ∑ z : Grid p r s, hit a (dot d z) * hit b (dot t z)

def down (hf : f ≤ r+s) : RingN p r s →+* ZMod (p^f) :=
  ZMod.castHom (Nat.pow_dvd_pow p hf) _

theorem same (d t : Dir p r s) (chart : d.1.isLeft=t.1.isLeft) (a b : RingN p r s) :
    let c := (slope t : RingN p r s) - slope d
    let g := (p^(r+s)).gcd c.val
    fiber d t a b = if g ∣ (b-a).val then (g:ℝ) else 0 := by
  unfold fiber
  rw [Fintype.sum_prod_type]
  rcases d with ⟨x,i⟩
  rcases t with ⟨y,j⟩
  have h := same_chart (slope (x,i) : RingN p r s) (slope (y,j)) a b
  cases x with
  | inl u =>
    cases y with
    | inl v => exact h
    | inr v => simp at chart
  | inr u =>
    cases y with
    | inl v => simp at chart
    | inr v => rw [Finset.sum_comm];exact h

private theorem transverse (hp : Nat.Prime p) (u : Fin (p^(r+1))) (v : Fin (p^r))
    (i j : Fin (p^(s-1))) (a b : RingN p r s) :
    fiber (.inl u,i) (.inr v,j) a b = 1 := by
  have slope2 : (slope (Sum.inr v,j) : RingN p r s) =
      (p:RingN p r s)*((v.val:RingN p r s)+p^r*j.val) := by
    simp only [slope,Nat.cast_add,Nat.cast_mul,Nat.cast_pow,pow_succ]
    ring
  unfold fiber
  rw [Fintype.sum_prod_type]
  simp only [dot,hit,slope2]
  have comm (x y : RingN p r s) :
      y + (p:RingN p r s)*(v.val+p^r*j.val)*x = (p:RingN p r s)*(v.val+p^r*j.val)*x + y :=
    add_comm _ _
  simp_rw [comm]
  exact mixed_chart hp (m:=r+s) rfl _ _ a b

theorem opposite (hp : Nat.Prime p) (d t : Dir p r s) (chart : d.1.isLeft≠t.1.isLeft)
    (a b : RingN p r s) : fiber d t a b=1 := by
  rcases d with ⟨x,i⟩
  rcases t with ⟨y,j⟩
  cases x with
  | inl u =>
    cases y with
    | inl v => simp at chart
    | inr v => exact transverse hp u v i j a b
  | inr u =>
    cases y with
    | inr v => simp at chart
    | inl v =>
      rw [←transverse hp v u j i b a]
      exact Finset.sum_congr rfl (fun _ _ => mul_comm _ _)

private theorem divides {n d : ℕ} [NeZero n] (hd : d ∣ n) (a b : ZMod n) :
    d ∣ (b-a).val ↔ ZMod.castHom hd (ZMod d) a = ZMod.castHom hd (ZMod d) b := by
  let low := ZMod.castHom hd (ZMod d)
  have lift (z : ZMod n) : (z.val:ZMod d)=low z := by
    rw [←map_natCast low,ZMod.natCast_zmod_val]
  rw [dvd_val_sub_iff hd,←ZMod.natCast_eq_natCast_iff,lift,lift,eq_comm]

private theorem slope_depth (hp : Nat.Prime p) (d t : Dir p r s)
    (chart : d.1.isLeft=t.1.isLeft)
    (hg : (p^(r+s)).gcd ((slope t: RingN p r s)-slope d).val = p^f)
    (hk : 1≤k) (hs : k ≤ s) : agree k d t ↔ k≤f-r := by
  have dd : p^(r+k) ∣ p^(r+s) := Nat.pow_dvd_pow p (by omega)
  have iff : r+k≤f ↔ k≤f-r := by omega
  rw [←iff,←Nat.pow_dvd_pow_iff_le_right hp.one_lt,←hg,Nat.dvd_gcd_iff,
      and_iff_right dd,divides dd,map_natCast,map_natCast,ZMod.natCast_eq_natCast_iff,
      slope_agree hp.pos chart hk]

theorem layer (hp : Nat.Prime p) (d t : Dir p r s) :
    ∃ f, ∃ hf : f≤r+s, (∀ k ∈ Finset.Icc 1 s, agree k d t ↔ k≤f-r) ∧
      ∀ a b, fiber d t a b = if down hf a = down hf b then (p:ℝ)^f else 0 := by
  by_cases chart : d.1.isLeft=t.1.isLeft
  · obtain ⟨f,hf,hg⟩ := gcd_power hp (m:=r+s) rfl ((slope t:RingN p r s)-slope d).val
    refine ⟨f,hf,?_,?_⟩
    · intro k hk
      obtain ⟨h1,h2⟩ := Finset.mem_Icc.mp hk
      exact slope_depth hp d t chart hg h1 h2
    · intro a b
      rw [same d t chart]
      simp only [hg,divides (Nat.pow_dvd_pow p hf),Nat.cast_pow,down]
      rfl
  · refine ⟨0,Nat.zero_le _,?_,?_⟩
    · intro k hk
      have h1 := (Finset.mem_Icc.mp hk).1
      have diff : d.1≠t.1 := fun e => chart (congrArg Sum.isLeft e)
      simp [agree,diff,show k≠0 by omega,show ¬k≤0 by omega]
    · intro a b
      rw [opposite hp d t chart]
      have z : Subsingleton (ZMod (p^0)) := by rw [pow_zero];infer_instance
      simp
      exact z.elim _ _

end PPR.Gram
