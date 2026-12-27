import LowMark
import SubsetMatch
import Plateau

/-!
A column with no local mark has equal densities bounded by the flat
product. If a mark occurs, its orientation contributes a lower factor
2 + δ, even when a different prime has a mark of the opposite sign.
-/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits Finset
open scoped Fin.CommRing

private theorem marked_layer_lower {p e m d : ℕ} {δ : ℝ} (hp : 2 < p) (he : 0 < e)
    (hs : δ ≤ markExtra (p^e*m) p) (hd : p ∣ d) :
    let b := baseWeight (1/(p:ℝ))
    (2+δ)*b ≤ layer p d e b (1-(1/(p:ℝ))^2) := by
  intro b
  obtain ⟨_,_,hc,hb⟩ := power_bounds hp
  have hb0 : 0 ≤ b := le_trans (by norm_num) hb
  by_cases h : e = 1
  · subst e
    have hp1 : 1 < (p:ℝ) := by exact_mod_cast (show 1 < p by omega)
    have hs' : δ ≤ 1/((p:ℝ)-1) := by
      unfold markExtra at hs
      split at hs
      · exact hs.trans (by have := sub_pos.mpr hp1; positivity)
      exact hs
    simp only [layer,sum_range_one,pow_zero,pow_one,one_dvd,hd,ite_true]
    refine le_trans (mul_le_mul_of_nonneg_right (add_le_add_right hs' 2) hb0) ?_
    apply le_of_eq
    unfold b baseWeight
    have hp0 : 0 < (p:ℝ) := by linarith
    have hdiff : 0 < (p:ℝ)-1 := by linarith
    field_simp
    ring
  have h2 : 2 ≤ e := by omega
  have hs0 : δ ≤ 0 := by
    rw [markExtra,ite_eq_left (dvd_mul_of_dvd_left (Nat.pow_dvd_pow p h2) m)] at hs
    exact hs
  let f := fun j : ℕ => if p^j ∣ d then b else 0
  have hf : ∑ j ∈ range 2, f j = 2*b := by
    simp [f,sum_range_succ,hd,two_mul]
  refine le_trans (mul_le_mul_of_nonneg_right (show 2+δ ≤ 2 by linarith) hb0) ?_
  rw [← hf,layer]
  refine le_add_of_le_of_nonneg (sum_le_sum_of_subset_of_nonneg
    (range_mono h2) (fun j _ _ => by unfold f; split <;> simp [hb0])) ?_
  split <;> linarith

private theorem local_mark {p e m : ℕ} [NeZero p] {δ : ℝ} (hp : p.Prime) (ho : 2 < p)
    (he : 0 < e) (hs : δ ≤ markExtra (p^e*m) p) (u : Primitive (p^e)) :
    (countDensity u = countDensity (primitiveNeg u) ∧ countDensity u ≤ 1-(1/(p:ℝ))^2) ∨
      (2+δ)*baseWeight (1/(p:ℝ)) ≤ countDensity u ∨
      (2+δ)*baseWeight (1/(p:ℝ)) ≤ countDensity (primitiveNeg u) := by
  have hn : p ∣ (primitiveNeg u).val.2.val ↔ p ∣ u.val.2.val := by
    change p ∣ (-u.val.2).val ↔ _
    rw [← not_iff_not,← prime_power_unit hp he,← prime_power_unit hp he,
      Fin.cast_val_eq_self,Fin.cast_val_eq_self]
    exact ⟨fun h => by simpa using h.neg,fun h => h.neg⟩
  simp only [layer_density hp he,hn]
  by_cases hd : p ∣ u.val.2.val
  · rw [ite_eq_left hd,ite_eq_left hd]
    exact Or.inl ⟨rfl,le_rfl⟩
  rw [ite_eq_right hd,ite_eq_right hd]
  by_cases hu : p ∣ u.val.2.val+1
  · exact Or.inr (Or.inl (marked_layer_lower ho he hs hu))
  by_cases hv : p ∣ (primitiveNeg u).val.2.val+1
  · exact Or.inr (Or.inr (marked_layer_lower ho he hs hv))
  rw [layer_ordinary he hu,layer_ordinary he hv]
  obtain ⟨hr,_,hc,_⟩ := power_bounds ho
  exact Or.inl ⟨rfl,mul_le_of_le_one_right (by linarith) (by linarith)⟩

private theorem bound_crt {l m : ℕ} [NeZero l] [NeZero m] (c : l.Coprime m)
    (z : Primitive (l*m)) :
    countDensity z = countDensity (primitiveCRT c z).1 * countDensity (primitiveCRT c z).2 := by
  have h : localCount z = localCount (primitiveCRT c z).1 * localCount (primitiveCRT c z).2 :=
    orientedCRT c z
  unfold countDensity
  rw [Fintype.card_congr (primitiveCRT c),Fintype.card_prod,h]
  push_cast
  ring

private def MarkBoundAt (n : ℕ) [NeZero n] (δ : ℝ) :=
  ∀ z : Primitive n, (countDensity z = countDensity (primitiveNeg z) ∧
      countDensity z ≤ flatDensity n) ∨ (2+δ)*floorDensity n ≤ countDensity z ∨
    (2+δ)*floorDensity n ≤ countDensity (primitiveNeg z)

theorem mark_bound (N : ℕ) (hn : 0 < N) (ho : Odd N)
    (hq : ∀ q ∈ N.primeFactors, 5 ≤ q) [NeZero N] {δ : ℝ}
    (hs : ∀ q ∈ N.primeFactors, δ ≤ markExtra N q) (z : Primitive N) :
    (countDensity z = countDensity (primitiveNeg z) ∧ countDensity z ≤ flatDensity N) ∨
    (2+δ)*floorDensity N ≤ countDensity z ∨ (2+δ)*floorDensity N ≤ countDensity (primitiveNeg z) := by
  refine odd_induction (P := fun n => ∀ [NeZero n], (∀ q ∈ n.primeFactors, 5 ≤ q) →
    (∀ q ∈ n.primeFactors, δ ≤ markExtra n q) → MarkBoundAt n δ) ?_ ?_ N hn ho hq hs z
  · intro _ _ _ x
    obtain ⟨y,hy,hy'⟩ := matched_one
    rw [show x = y from Subtype.ext (Subsingleton.elim _ _),hy,hy']
    exact Or.inl ⟨rfl,by simp [flatDensity]⟩
  intro p e m hp hodd he hm hmo hc ih _ hp5 hex x
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero m := ⟨hm.ne'⟩
  have hpc := (Nat.coprime_pow_left_iff he p m).mp hc
  have hnot : p ∉ m.primeFactors := fun h =>
    hp.coprime_iff_not_dvd.mp hpc (Nat.mem_primeFactors.mp h).2.1
  have hfac : (p^e*m).primeFactors = insert p m.primeFactors := by
    rw [Nat.primeFactors_mul (pow_ne_zero e hp.ne_zero) hm.ne',
      Nat.primeFactors_pow p he.ne', hp.primeFactors,singleton_union]
  rw [hfac] at hp5 hex
  have htail (q : ℕ) (h : q ∈ m.primeFactors) : δ ≤ markExtra m q := by
    have hqp : q ≠ p := fun eq => hnot (eq ▸ h)
    have hcq : Nat.Coprime (q^2) (p^e) :=
      (((Nat.coprime_primes (Nat.prime_of_mem_primeFactors h) hp).mpr hqp).pow_left 2).pow_right e
    simpa only [markExtra,hcq.dvd_mul_left] using hex q (mem_insert_of_mem h)
  let u := (primitiveCRT hc x).1
  let v := (primitiveCRT hc x).2
  let b := baseWeight (1/(p:ℝ))
  have hhead (w : Primitive (p^e)) : b ≤ countDensity w := by
    have hb : 0 ≤ b := le_trans (by norm_num) (power_bounds hodd).2.2.2
    refine le_trans ?_ ((site hp he hodd).low true w)
    apply le_mul_of_one_le_right hb
    split <;> norm_num
  have from_head (w : Primitive (p^e)) (t : Primitive m)
      (h : (2+δ)*b ≤ countDensity w) :
      (2+δ)*(b*floorDensity m) ≤ countDensity w*countDensity t := by
    rw [← mul_assoc]
    exact mul_le_mul h (density_floor m hm hmo t) (floor_bounds m).1.le
      (by unfold countDensity; positivity)
  have from_tail (w : Primitive (p^e)) (t : Primitive m)
      (h : (2+δ)*floorDensity m ≤ countDensity t) :
      (2+δ)*(b*floorDensity m) ≤ countDensity w*countDensity t := by
    have hb : 0 ≤ b := le_trans (by norm_num) (power_bounds hodd).2.2.2
    rw [mul_left_comm]
    exact (mul_le_mul_of_nonneg_left h hb).trans
      (mul_le_mul_of_nonneg_right (hhead w) (by unfold countDensity; positivity))
  have hflat : flatDensity (p^e*m) = (1-(1/(p:ℝ))^2)*flatDensity m := by
    rw [flatDensity,hfac,prod_insert hnot]
    rfl
  rw [floorDensity_mul hp he hm hpc,hflat,bound_crt hc x,bound_crt hc (primitiveNeg x),
    fourNegCRT hc x]
  rcases local_mark hp hodd he (hex p (mem_insert_self _ _)) u with ⟨hu,huf⟩ | hu | hu
  · rcases ih (fun q h => hp5 q (mem_insert_of_mem h)) htail v with ⟨hv,hvf⟩ | hv | hv
    · refine Or.inl ⟨congrArg₂ (· * ·) hu hv,?_⟩
      exact mul_le_mul huf hvf (by unfold countDensity; positivity)
        (le_trans (by norm_num) (power_bounds hodd).2.2.1)
    · exact Or.inr (Or.inl (from_tail u v hv))
    · exact Or.inr (Or.inr (from_tail (primitiveNeg u) (primitiveNeg v) hv))
  · exact Or.inr (Or.inl (from_head u v hu))
  · exact Or.inr (Or.inr (from_head (primitiveNeg u) (primitiveNeg v) hu))

end FareyProfile
#print axioms FareyProfile.mark_bound
