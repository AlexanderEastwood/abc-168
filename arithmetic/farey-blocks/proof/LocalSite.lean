import Counts
import Paired

/-!
A local site at an odd prime power. Its density counts actual length-three
words from the identity frame, with respect to the uniform measure on
oriented primitive columns. The two marks are disjoint modulo an odd prime.
-/

noncomputable section
namespace FareyProfile

open FareyMoment FareyMoment.Digits Finset
open scoped Fin.CommRing

variable {n : ℕ} [NeZero n]

def primitiveNeg (x : Primitive n) : Primitive n := ⟨-x.val, unimod_neg x.property⟩

theorem primitiveNeg_inv : Function.Involutive (primitiveNeg (n := n)) :=
  fun x => Subtype.ext (neg_neg x.val)

theorem primitiveNeg_free (hn : 2 < n) (x : Primitive n) : primitiveNeg x ≠ x := by
  intro e
  obtain ⟨v,hv⟩ := x.property
  have h : -x.val = x.val := congrArg Subtype.val e
  have he : det (-x.val) v = -det x.val v := by
    simp only [det, Prod.fst_neg, Prod.snd_neg]
    ring
  rw [h,hv] at he
  have hz : ((2 : ℕ) : Fin n) = 0 := by
    rw [Nat.cast_ofNat, ← one_add_one_eq_two]
    exact eq_neg_iff_add_eq_zero.mp he
  exact hn.not_ge (Nat.le_of_dvd (by decide) (Fin.natCast_eq_zero.mp hz))

def orient : Bool → Equiv.Perm (Primitive n)
  | true => Equiv.refl _
  | false => ⟨primitiveNeg, primitiveNeg, primitiveNeg_inv, primitiveNeg_inv⟩

def localCount (x : Primitive n) : ℕ := orientedCount x.val.1 x.val.2

def wordColumn (w : Fin 3 → Fin n) : Primitive n :=
  let f := run (initial n) w
  ⟨f.u, f.v, f.unitDet⟩

theorem localCount_sum (n : ℕ) [NeZero n] :
    ∑ x : Primitive n, localCount x = n^3 := by
  have aux (x : Primitive n) : localCount x =
      ∑ w : Fin 3 → Fin n, if wordColumn w = x then 1 else 0 := by
    simp only [localCount, orientedCount, OrientedWords, Fintype.card_subtype, card_filter]
    apply sum_congr rfl
    intro w _
    have e : (run (initial n) w).u = (x.val.1, x.val.2) ↔ wordColumn w = x :=
      ⟨fun h => Subtype.ext h, fun h => congrArg Subtype.val h⟩
    simp only [e]
  simp_rw [aux]
  rw [sum_comm]
  simp

def uniformWeight (n : ℕ) [NeZero n] : ℝ := 1 / (Fintype.card (Primitive n) : ℝ)

def countDensity (x : Primitive n) : ℝ :=
  (Fintype.card (Primitive n) : ℝ) * (localCount x : ℝ) / (n : ℝ)^3

private theorem card_pos_real (n : ℕ) [NeZero n] :
    0 < (Fintype.card (Primitive n) : ℝ) := by
  have h : 0 < Fintype.card (Primitive n) :=
    Fintype.card_pos_iff.mpr ⟨⟨(1,0), (0,1), by simp [det]⟩⟩
  exact_mod_cast h

theorem weight_density (x : Primitive n) :
    uniformWeight n * countDensity x = (localCount x : ℝ) / (n : ℝ)^3 := by
  unfold uniformWeight countDensity
  have h := card_pos_real n
  field_simp

theorem norm_density (b : Bool) (n : ℕ) [NeZero n] :
    (∑ x : Primitive n, uniformWeight n * countDensity (orient b x)) = 1 := by
  simp only [weight_density]
  rw [← sum_div, ← Nat.cast_sum, Equiv.sum_comp (orient b) localCount, localCount_sum,
    Nat.cast_pow, div_self (pow_ne_zero 3 (Nat.cast_ne_zero.mpr (NeZero.ne n)))]

variable {p e : ℕ} [NeZero p]

private theorem disjoint_marks (hp : p.Prime) (he : 0 < e) (ho : 2 < p)
    (d : Fin (p^e)) (h : p ∣ d.val + 1) : ¬p ∣ (-d).val + 1 := by
  intro h'
  have hd : d ≠ 0 := by
    intro hd
    rw [hd, Fin.val_zero, zero_add] at h
    exact hp.not_dvd_one h
  rw [Fin.val_neg, ite_eq_right hd] at h'
  have ht := dvd_add h h'
  rw [show d.val+1 + (p^e-d.val+1) = p^e+2 by omega] at ht
  exact ho.not_ge (Nat.le_of_dvd (by decide) ((Nat.dvd_add_right (dvd_pow_self p he.ne')).mp ht))

omit [NeZero p] in
private theorem ratio_range (ho : 2 < p) : 0 ≤ 1/(p : ℝ) ∧ 1/(p : ℝ) ≤ 1/3 := by
  have h3 : (3 : ℝ) ≤ p := by exact_mod_cast ho
  exact ⟨by positivity, one_div_le_one_div_of_le (by norm_num) h3⟩

private theorem card_real (hp : p.Prime) (he : 0 < e) :
    (Fintype.card (Primitive (p^e)) : ℝ) =
      ((p : ℝ)^(e-1) * p)^2 - ((p : ℝ)^(e-1))^2 := by
  have hle : p^(e-1) ≤ p^e := Nat.pow_le_pow_right hp.pos (by omega)
  rw [primitive_card hp he, Nat.cast_sub (Nat.pow_le_pow_left hle 2)]
  conv_lhs => rw [← Nat.pow_pred_mul he]
  push_cast
  rfl

def marked (p : ℕ) (x : Primitive n) : Bool := decide (p ∣ x.val.2.val + 1)

private theorem hit_rate (hp : p.Prime) (he : 0 < e) (ho : 2 < p) (b : Bool) :
    (∑ x : Primitive (p^e), if marked p (orient b x) then uniformWeight (p^e) else 0) =
      rate (1/(p:ℝ)) := by
  rw [Equiv.sum_comp (orient b) (fun x : Primitive (p^e) =>
    if marked p x then uniformWeight (p^e) else 0)]
  simp only [marked, decide_eq_true_eq]
  rw [← sum_filter, sum_const, nsmul_eq_mul, marked_card hp he, uniformWeight,
    ← mul_div_assoc, mul_one]
  have hden := card_pos_real (p^e)
  have hpos : 0 < (p:ℝ) := by exact_mod_cast hp.pos
  have hs : 0 < 1 - (1/(p:ℝ))^2 := by
    obtain ⟨hr,hu⟩ := ratio_range ho
    nlinarith
  rw [rate, div_eq_div_iff hden.ne' hs.ne', card_real hp he]
  conv_lhs => rw [← Nat.pow_pred_mul he]
  push_cast
  field_simp

private theorem base_formula (hp : p.Prime) (he : 0 < e) :
    baseWeight (1/(p:ℝ)) =
      (Fintype.card (Primitive (p^e)) : ℝ) * ((p^e).totient : ℝ) / ((p^e:ℕ):ℝ)^3 := by
  have hpos : 0 < (p:ℝ) := by exact_mod_cast hp.pos
  rw [baseWeight, card_real hp he, Nat.totient_prime_pow hp he,
      Nat.cast_mul, Nat.cast_sub hp.one_lt.le, Nat.cast_one, ← Nat.pow_pred_mul he]
  push_cast
  field_simp

private theorem local_lower (hp : p.Prime) (he : 0 < e) (x : Primitive (p^e)) :
    baseWeight (1/(p:ℝ)) * (1 + if marked p x then 1 else 0) ≤ countDensity x := by
  have h := prime_power_bound hp he x.val.1 x.val.2 x.property
  rw [base_formula hp he, countDensity, div_mul_eq_mul_div, mul_assoc]
  apply div_le_div_of_nonneg_right _ (by positivity)
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  simp only [marked, decide_eq_true_eq, localCount]
  exact_mod_cast h

def site (hp : p.Prime) (he : 0 < e) (ho : 2 < p) : Site where
  X := Primitive (p^e)
  r := 1/(p:ℝ)
  range := ratio_range ho
  μ _ := uniformWeight (p^e)
  nn _ := by unfold uniformWeight; positivity
  prob := by
    rw [sum_const, card_univ, nsmul_eq_mul, uniformWeight, one_div,
      mul_inv_cancel₀ (card_pos_real _).ne']
  D b x := countDensity (orient b x)
  norm b := norm_density b _
  mark b x := marked p (orient b x)
  disj x := by
    change decide (p ∣ x.val.2.val + 1) = true → decide (p ∣ (-x.val.2).val + 1) = false
    simp only [decide_eq_true_eq, decide_eq_false_iff_not]
    exact disjoint_marks hp he ho _
  hit b := hit_rate hp he ho b
  low b x := local_lower hp he (orient b x)

theorem site_mu_neg (hp : p.Prime) (he : 0 < e) (ho : 2 < p)
    (x : Primitive (p^e)) :
    (site hp he ho).μ (primitiveNeg x) = (site hp he ho).μ x := rfl

theorem site_flip (hp : p.Prime) (he : 0 < e) (ho : 2 < p)
    (x : Primitive (p^e)) :
    (site hp he ho).D true (primitiveNeg x) = (site hp he ho).D false x := rfl

theorem site_probability (hp : p.Prime) (he : 0 < e) (ho : 2 < p)
    (b : Bool) (x : Primitive (p^e)) :
    (site hp he ho).μ x * (site hp he ho).D b x =
      (localCount (orient b x) : ℝ) / ((p^e:ℕ):ℝ)^3 :=
  weight_density (orient b x)

/-- Both signs use the same oriented primitive sample space.
Negation is free because the prime power is greater than two. -/
def pairedSite (hp : p.Prime) (he : 0 < e) (ho : 2 < p) : PairedSite where
  site := site hp he ho
  σ := primitiveNeg
  inv := primitiveNeg_inv
  free := primitiveNeg_free (ho.trans_le (Nat.le_self_pow he.ne' p))
  stat := site_mu_neg hp he ho
  flip := site_flip hp he ho

end FareyProfile
#print axioms FareyProfile.localCount_sum
#print axioms FareyProfile.site
#print axioms FareyProfile.site_probability
#print axioms FareyProfile.pairedSite
