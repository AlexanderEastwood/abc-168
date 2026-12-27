import JointOrder
import RemoveThree
import DivisorOrder

/-! A least representative among *all* divisors. The sole possible
change of prime support is the deletion of one copy of 3. -/
noncomputable section
namespace FareyProfile

def dropsThree (n : ℕ) : Prop :=
  3 ∣ n ∧ ¬9 ∣ n ∧ walk3 (n/3) = walk3 n

def leastLevel (n : ℕ) : ℕ := by
  classical
  exact if dropsThree n then reduced (n/3) else reduced n

theorem leastLevel_pos (n : ℕ) : 0 < leastLevel n := by
  unfold leastLevel
  split <;> exact reduced_pos _

theorem leastLevel_dvd {n : ℕ} (hn : 0 < n) : leastLevel n ∣ n := by
  unfold leastLevel
  split
  · rename_i h
    have hd := Nat.div_dvd_of_dvd h.1
    exact dvd_trans (reduced_dvd (Nat.pos_of_dvd_of_pos hd hn)) hd
  exact reduced_dvd hn

theorem leastLevel_eq {n : ℕ} (hn : 0 < n) (ho : Odd n) :
    walk3 (leastLevel n) = walk3 n := by
  unfold leastLevel
  split
  · rename_i h
    have hd := Nat.div_dvd_of_dvd h.1
    exact (same_support_reduced (Nat.pos_of_dvd_of_pos hd hn) (ho.of_dvd_nat hd)).1.trans h.2.2
  exact (same_support_reduced hn ho).1

theorem leastLevel_reduced {n : ℕ} (hn : 0 < n) : leastLevel n ∣ reduced n := by
  unfold leastLevel
  split
  · rename_i h
    have hc := Nat.prime_three.coprime_iff_not_dvd.mpr
      (show ¬ 3 ∣ n/3 from fun hd => h.2.1 ((Nat.dvd_div_iff_mul_dvd h.1).mp hd))
    have h' := reduced_three (Nat.pos_of_dvd_of_pos (Nat.div_dvd_of_dvd h.1) hn) hc
    rwa [Nat.mul_div_cancel' h.1] at h'
  exact dvd_refl _

private theorem equal_support {d n : ℕ} (hn : 0 < n) (ho : Odd n) (hd : d ∣ n)
    (he : walk3 d = walk3 n) (hq : 3 ∣ n → 3 ∣ d) : d.primeFactors = n.primeFactors := by
  refine Finset.Subset.antisymm (Nat.primeFactors_mono hd hn.ne') ?_
  intro q h
  obtain ⟨hp,hpn,_⟩ := Nat.mem_primeFactors.mp h
  refine Nat.mem_primeFactors.mpr ⟨hp,?_,(Nat.pos_of_dvd_of_pos hd hn).ne'⟩
  by_cases hq3 : q = 3
  · subst q
    exact hq hpn
  have h5 : 5 ≤ q := by
    have h2 := hp.two_le
    have hodd := ho.of_dvd_nat hpn
    rw [Nat.odd_iff] at hodd
    omega
  exact of_not_not fun hpd => (missing_strict hn ho hd hp h5 hpn hpd).ne he

private theorem cannot_skip_nine {d n : ℕ} (hn : 0 < n) (ho : Odd n) (hd : d ∣ n)
    (he : walk3 d = walk3 n) (h3 : ¬ 3 ∣ d) : ¬ 9 ∣ n := by
  intro h9
  have hc := (Nat.prime_three.coprime_iff_not_dvd.mpr h3).pow_left 2
  have h9d : 9*d ∣ n := hc.mul_dvd_of_dvd_of_dvd h9 hd
  have hnd := Nat.pos_of_dvd_of_pos h9d hn
  have hod := ho.of_dvd_nat h9d
  have h3d : 3*d ∣ 9*d := mul_dvd_mul_right (by decide : 3 ∣ 9) d
  have hdx : d ∣ 3*d := dvd_mul_left _ _
  have he' : walk3 (3*d) = walk3 (9*d) := le_antisymm (divisor_order hnd hod h3d)
    ((divisor_order hn ho h9d).trans (he ▸ divisor_order
      (Nat.pos_of_dvd_of_pos h3d hnd) (hod.of_dvd_nat h3d) hdx))
  have hs := equal_support hnd hod h3d he' (fun _ => dvd_mul_right _ _)
  have hdr := (same_support_order hnd hod h3d hs).2.1.mp he'
  have hx := dvd_trans (nine_kept hnd (dvd_mul_right 9 d)) hdr
  exact h3 (Nat.dvd_of_mul_dvd_mul_left (by decide : 0 < 3) hx)

theorem leastLevel_iff {d n : ℕ} (hn : 0 < n) (ho : Odd n) (hd : d ∣ n) :
    walk3 d = walk3 n ↔ leastLevel n ∣ d := by
  constructor
  · intro he
    by_cases h3 : 3 ∣ n → 3 ∣ d
    · have hs := equal_support hn ho hd he h3
      exact dvd_trans (leastLevel_reduced hn) ((same_support_order hn ho hd hs).2.1.mp he)
    push Not at h3
    obtain ⟨h3n,h3d⟩ := h3
    have hc := Nat.prime_three.coprime_iff_not_dvd.mpr h3d
    have h9 := cannot_skip_nine hn ho hd he h3d
    have hdom := Nat.div_dvd_of_dvd h3n
    have hN := Nat.pos_of_dvd_of_pos hdom hn
    have hOdd := ho.of_dvd_nat hdom
    have hdN := Nat.dvd_div_of_mul_dvd (hc.mul_dvd_of_dvd_of_dvd h3n hd)
    have he' : walk3 (n/3) = walk3 n :=
      le_antisymm (divisor_order hn ho hdom)
        (he ▸ divisor_order hN hOdd hdN)
    have hs := equal_support hN hOdd hdN (he.trans he'.symm)
      (fun h => (h9 ((Nat.dvd_div_iff_mul_dvd h3n).mp h)).elim)
    have ht : dropsThree n := ⟨h3n,h9,he'⟩
    rw [leastLevel,ite_eq_left ht]
    exact (same_support_order hN hOdd hdN hs).2.1.mp (he.trans he'.symm)
  · intro h
    refine le_antisymm (divisor_order hn ho hd) ?_
    rw [← leastLevel_eq hn ho]
    exact divisor_order (Nat.pos_of_dvd_of_pos hd hn) (ho.of_dvd_nat hd) h

theorem leastLevel_idem {n : ℕ} (hn : 0 < n) (ho : Odd n) :
    leastLevel (leastLevel n) = leastLevel n := by
  have hp := leastLevel_pos n
  have h := leastLevel_dvd hn
  have hd := leastLevel_dvd hp
  exact Nat.dvd_antisymm hd ((leastLevel_iff hn ho (dvd_trans hd h)).mp
    ((leastLevel_eq hp (ho.of_dvd_nat h)).trans (leastLevel_eq hn ho)))

theorem leastLevel_comparable {d n : ℕ} (hn : 0 < n) (ho : Odd n) (hd : d ∣ n) :
    walk3 d = walk3 n ↔ leastLevel d = leastLevel n := by
  have hp := Nat.pos_of_dvd_of_pos hd hn
  have hod := ho.of_dvd_nat hd
  constructor
  · intro he
    have h := (leastLevel_iff hn ho hd).mp he
    exact Nat.dvd_antisymm
      ((leastLevel_iff hp hod h).mp ((leastLevel_eq hn ho).trans he.symm))
      ((leastLevel_iff hn ho (dvd_trans (leastLevel_dvd hp) hd)).mp
        ((leastLevel_eq hp hod).trans he))
  intro h
  exact (leastLevel_eq hp hod).symm.trans ((congrArg walk3 h).trans (leastLevel_eq hn ho))

end FareyProfile
#print axioms FareyProfile.leastLevel_pos
#print axioms FareyProfile.leastLevel_dvd
#print axioms FareyProfile.leastLevel_eq
#print axioms FareyProfile.leastLevel_reduced
#print axioms FareyProfile.leastLevel_iff
#print axioms FareyProfile.leastLevel_idem
#print axioms FareyProfile.leastLevel_comparable
