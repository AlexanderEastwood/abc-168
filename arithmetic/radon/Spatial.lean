import Mathlib

/-!
The two normalized charts over ℤ/343ℤ. Varying the lift within a fixed
chart entry adds 49 times an integer to the variable coefficient.
-/
namespace Spatial

abbrev Dir := Fin 49 ⊕ Fin 7

def dot (d : Dir) (l : Fin 7) (x y : ZMod 343) : ZMod 343 :=
  match d with
  | .inl i => x + (i.val + 49 * (l.val : ZMod 343)) * y
  | .inr j => (7 * (j.val : ZMod 343) + 49 * l.val) * x + y

private abbrev R := ZMod 343
private def red : R →+* ZMod 49 := ZMod.castHom (by decide : 49 ∣ 343) (ZMod 49)
private def baseX (d : Dir) : R := Sum.elim (fun _ => 1) (fun _ => 0) d
private def baseY (d : Dir) : R := Sum.elim (fun _ => 0) (fun _ => 1) d
private def det (d : Dir) (l : Fin 7) (e : Dir) (r : Fin 7) : R :=
  dot d l 1 0 * dot e r 0 1 - dot d l 0 1 * dot e r 1 0

private theorem lift_cast (a : R) : red a = (a.val : ZMod 49) := by
  exact (map_natCast red a.val).symm.trans (congrArg red (ZMod.natCast_zmod_val a)) |>.symm

private theorem small_gcd (a : R) {b : ℕ} (le : a.val.gcd 343 ∣ b) :
    ∃ t : R, a * t = (b : R) := by
  obtain ⟨r,hr⟩ := le
  refine ⟨a⁻¹ * r, ?_⟩
  rw [←mul_assoc,ZMod.mul_inv_eq_gcd,hr,Nat.cast_mul]

private theorem move49 (a : R) (ne : a ≠ 0) : ∃ t : R, a*t=49 := by
  have aux : a.val.gcd 343 ∣ 49 := by
    obtain ⟨k,hk,h⟩ := (Nat.dvd_prime_pow (p:=7) (m:=3) (by decide) (i:=a.val.gcd 343)).mp
      (Nat.gcd_dvd_right _ _)
    have bad : ¬ (343:ℕ) ∣ a.val := by
      intro hn
      exact ne ((ZMod.val_eq_zero a).mp (Nat.eq_zero_of_dvd_of_lt hn a.val_lt))
    have hd := Nat.gcd_dvd_left a.val 343
    rw [h] at hd ⊢
    have low : k ≤ 2 := by
      by_contra nope
      have k3 : k = 3 := by omega
      rw [k3] at hd
      exact bad hd
    exact Nat.pow_dvd_pow 7 low
  simpa using small_gcd a aux

private theorem move7 (a : R) (ne : red a ≠ 0) : ∃ t : R, a*t=7 := by
  have aux : a.val.gcd 343 ∣ 7 := by
    obtain ⟨k,hk,h⟩ := (Nat.dvd_prime_pow (p:=7) (m:=3) (by decide) (i:=a.val.gcd 343)).mp
      (Nat.gcd_dvd_right _ _)
    have bad : ¬ (49:ℕ) ∣ a.val := by
      intro hn
      exact ne ((lift_cast a).trans ((ZMod.natCast_eq_zero_iff _ _).mpr hn))
    have hd := Nat.gcd_dvd_left a.val 343
    rw [h] at hd ⊢
    have low : k ≤ 1 := by
      by_contra nope
      exact bad (Nat.dvd_trans (Nat.pow_dvd_pow 7 (show 2≤k by omega)) hd)
    simpa using Nat.pow_dvd_pow 7 low
  simpa using small_gcd a aux

private theorem split_lift {l r : Fin 7} (e : 49 * (l.val:R)=49 * (r.val:R)) : l=r := by
  have inj (j : Fin 7) : (49 * (j.val:R)).val = 49 * j.val := by
    rw [show 49 * (j.val:R) = ((49*j.val:ℕ):R) by norm_num,ZMod.val_natCast]
    exact Nat.mod_eq_of_lt (by omega)
  have h := congrArg ZMod.val e
  rw [inj,inj] at h
  exact Fin.ext (by omega)

private theorem distinct_lifts (d : Dir) (l r : Fin 7) (ne : l ≠ r) :
    det d l d r ≠ 0 := by
  intro eq
  apply ne
  apply split_lift
  cases d <;> simp [det,dot] at eq <;> grind

private theorem cross (x y : ZMod 49) :
    1-(7*x)*y ≠ 0 := by
  let project : ZMod 49 →+* ZMod 7 := ZMod.castHom (by decide : 7∣49) _
  intro h
  have e := congrArg project h
  have se : project 7=0 := by decide
  simp [se] at e
  exact (show (1:ZMod 7)≠0 by decide) e

private theorem distinct_base (d e : Dir) (l r : Fin 7) (ne : d ≠ e) :
    red (det d l e r) ≠ 0 := by
  have ze : red 49=0 := by decide
  have seven : red 7=7 := by decide
  cases d with
  | inl i =>
    cases e with
    | inl j =>
      intro h
      simp [det,dot,ze,sub_eq_zero] at h
      have h' := congrArg ZMod.val h
      rw [ZMod.val_natCast,ZMod.val_natCast,Nat.mod_eq_of_lt i.isLt,Nat.mod_eq_of_lt j.isLt] at h'
      apply ne
      congr 1
      exact Fin.ext (by omega)
    | inr j =>
      simp [det,dot,ze,seven,mul_comm (i.val:ZMod 49)]
      exact cross _ _
  | inr i =>
    cases e with
    | inl j =>
      intro h
      simp [det,dot,ze,seven] at h
      exact cross (i.val:ZMod 49) j.val (by rw [sub_eq_zero];exact (sub_eq_zero.mp h).symm)
    | inr j =>
      intro h
      simp [det,dot,ze,seven,sub_eq_zero] at h
      have h' := congrArg ZMod.val h
      have val (a : Fin 7) : (7 * (a.val:ZMod 49)).val=7*a.val := by
        rw [show 7 * (a.val:ZMod 49) = ((7*a.val:ℕ):ZMod 49) by norm_num,ZMod.val_natCast]
        exact Nat.mod_eq_of_lt (by omega)
      rw [val,val] at h'
      apply ne
      congr 1
      exact Fin.ext (by omega)

private def factor (d e : Dir) (r : Fin 7) : R := dot e r (baseX d) (baseY d)

private theorem chart_pair (d : Dir) (l r : Fin 7) :
    factor d d r=1 ∧ ∃ b : R, det d l d r = 49*b := by
  cases d with
  | inl i =>
    refine ⟨by simp [factor,dot,baseX,baseY],r.val - (l.val:R), ?_⟩
    simp [det,dot];ring
  | inr i =>
    refine ⟨by simp [factor,dot,baseX,baseY],l.val - (r.val:R), ?_⟩
    simp [det,dot];ring

private theorem chart_eval (d e : Dir) (l r : Fin 7) (t s : R) :
    dot e r (baseX d * t - dot d l 0 1 * s) (baseY d * t + dot d l 1 0 * s)
      = factor d e r*t + det d l e r*s := by
  cases e <;> simp [dot,factor,det] <;> ring

private def profile (H : Dir → Fin 7 → R → ℝ) (d : Dir) (l : Fin 7) (t : R)
    (e : Dir) (r : Fin 7) : ℝ :=
  ∑ s : R, H e r (factor d e r*t + det d l e r*s)

private theorem profile_zero (H : Dir → Fin 7 → R → ℝ)
    (zero : ∀ x y, ∑ d, ∑ l, H d l (dot d l x y) = 0)
    (d : Dir) (l : Fin 7) (t : R) :
    ∑ e, ∑ r, profile H d l t e r = 0 := by
  unfold profile
  have h (e : Dir) : (∑ r, ∑ s:R, H e r (factor d e r*t + det d l e r*s)) =
      ∑ s:R, ∑ r, H e r (factor d e r*t + det d l e r*s) := Finset.sum_comm
  simp_rw [h]
  rw [Finset.sum_comm]
  apply Finset.sum_eq_zero
  intro s _
  simp_rw [←chart_eval]
  exact zero _ _

private theorem translate (H : Dir → Fin 7 → R → ℝ)
    (d : Dir) (l : Fin 7) (t : R) (e : Dir) (r : Fin 7) (q : R)
    (sol : ∃ b : R, det d l e r * b = q) :
    profile H d l t e r = profile H d l (t+q) e r := by
  obtain ⟨b,hb⟩ := sol
  unfold profile
  apply Fintype.sum_equiv (Equiv.addRight (-(factor d e r*b)))
  intro s
  change H e r _ = H e r (factor d e r * (t+q) + det d l e r * (s + -(factor d e r*b)))
  rw [←hb]
  congr 1
  ring

private theorem select {α : Type} [Fintype α] (f g : α → ℝ)
    (eq : ∑ i, f i = ∑ i, g i) (d : α) (off : ∀ e, e ≠ d → f e=g e) : f d=g d := by
  classical
  have z : ∑ i, (f i - g i)=0 := by rw [Finset.sum_sub_distrib,eq,sub_self]
  rw [Finset.sum_eq_single d] at z
  · exact sub_eq_zero.mp z
  · intro e _ ne;rw [off e ne,sub_self]
  · intro bad; exact (bad (Finset.mem_univ _)).elim

private theorem block_shift (H : Dir → Fin 7 → R → ℝ)
    (zero : ∀ x y, ∑ d, ∑ l, H d l (dot d l x y) = 0)
    (d : Dir) (l : Fin 7) (t q : R) (dvd : ∃ a : R, 7*a=q) :
    ∑ r, profile H d l t d r = ∑ r, profile H d l (t+q) d r := by
  apply select (fun e => ∑ r, profile H d l t e r)
    (fun e => ∑ r, profile H d l (t+q) e r)
    ((profile_zero H zero d l t).trans (profile_zero H zero d l (t+q)).symm)
  intro e ne
  apply Finset.sum_congr rfl
  intro r _
  obtain ⟨b,hb⟩ := move7 _ (distinct_base d e l r (Ne.symm ne))
  obtain ⟨a,ha⟩ := dvd
  exact translate H d l t e r q ⟨b*a,by rw [←mul_assoc,hb,ha]⟩

private theorem diagonal (H : Dir → Fin 7 → R → ℝ)
    (d : Dir) (l : Fin 7) (t : R) :
    profile H d l t d l = (343:ℝ)*H d l t := by
  have z : det d l d l = 0 := by unfold det;ring
  simp [profile,z,(chart_pair d l l).1,ZMod.card]

/-- Every individual profile in a zero spatial sum is periodic with step 49.
The selector evaluates along fibers of one chosen lifted normal. -/
theorem isolate343 (H : Dir → Fin 7 → ZMod 343 → ℝ)
    (zero : ∀ x y, ∑ d, ∑ l, H d l (dot d l x y) = 0)
    (d : Dir) (l : Fin 7) (t : ZMod 343) : H d l t = H d l (t+49) := by
  have h := select (profile H d l t d) (profile H d l (t+49) d)
    (block_shift H zero d l t 49 ⟨7,by norm_num⟩) l
    (fun r ne => translate H d l t d r 49 (move49 _ (distinct_lifts d l r (Ne.symm ne))))
  rw [diagonal,diagonal] at h
  exact mul_left_cancel₀ (by norm_num : (343:ℝ) ≠ 0) h

private theorem periodic (f : R → ℝ) (per : ∀ t, f t=f (t+49)) (t w : R) :
    f t=f (t+49*w) := by
  have aux (n : ℕ) : f t=f (t+49*(n:R)) := by
    induction n with
    | zero => simp
    | succ i ih =>
      rw [Nat.cast_succ, mul_add, mul_one, ←add_assoc]
      exact ih.trans (per _)
  simpa using aux w.val

private theorem family_diag (H : Dir → Fin 7 → R → ℝ)
    (per : ∀ d l t, H d l t=H d l (t+49)) (d : Dir) (l r : Fin 7) (t : R) :
    profile H d l t d r = (343:ℝ)*H d r t := by
  obtain ⟨hf,b,hb⟩ := chart_pair d l r
  have every (s : R) : H d r (factor d d r*t+det d l d r*s) = H d r t := by
    rw [hf,one_mul,hb,mul_assoc]
    exact (periodic _ (per d r) t (b*s)).symm
  simp [profile,every,ZMod.card]

/-- At the next level, the sum over a common reduced normal has period 7. -/
theorem isolate49 (H : Dir → Fin 7 → ZMod 343 → ℝ)
    (zero : ∀ x y, ∑ d, ∑ l, H d l (dot d l x y) = 0)
    (per : ∀ d l t, H d l t = H d l (t+49)) (d : Dir) (t : ZMod 343) :
    ∑ l, H d l t = ∑ l, H d l (t+7) := by
  have h := block_shift H zero d 0 t 7 ⟨1,mul_one _⟩
  simp_rw [family_diag H per] at h
  rw [←Finset.mul_sum,←Finset.mul_sum] at h
  exact mul_left_cancel₀ (by norm_num : (343:ℝ) ≠ 0) h

#print axioms isolate343
#print axioms isolate49
end Spatial
