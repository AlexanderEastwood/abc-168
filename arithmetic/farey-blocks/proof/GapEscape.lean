import GapKinds
import BlockReverse

/-!
Opposite examples at every positive cardinality. Choose distinct primes
above the prescribed cutoff and 10^7 times the cardinality. The total
reciprocal cost is then small enough for the large-floor reversal theorem.
-/
noncomputable section
namespace FareyProfile.Seed
open Finset

private theorem valid_above (n T : ℕ) (ht : 11 ≤ T) :
    ∃ l : List ℕ, l.length = n ∧ Valid l ∧ ∀ q ∈ l, T < q := by
  induction n generalizing T with
  | zero => exact ⟨[],rfl,⟨by simp,by simp⟩,by simp⟩
  | succ n ih =>
    obtain ⟨p,hp,hpr⟩ := Nat.exists_infinite_primes (T+1)
    obtain ⟨l,hlen,hl,hgt⟩ := ih p (by omega)
    have hnot : p ∉ l := fun h => (hgt p h).false
    refine ⟨p::l,by rw [List.length_cons,hlen],⟨List.nodup_cons.mpr ⟨hnot,hl.nd⟩,?_⟩,?_⟩
    · intro q hq
      rcases List.mem_cons.mp hq with rfl|h
      · exact ⟨hpr,by omega⟩
      exact hl.pr q h
    · intro q hq
      rcases List.mem_cons.mp hq with rfl|h
      · omega
      exact lt_trans (by omega) (hgt q h)

theorem reversing_examples (n : ℕ) (hn : 1 ≤ n) (L : ℕ) :
    ∃ R : ℕ, R.primeFactors.card = n ∧ 1 < R ∧ Squarefree R ∧
      (∀ p ∈ R.primeFactors, max L 11 < p) ∧ ∀ B : ℕ, blockReversal R B := by
  obtain ⟨l,hlen,hl,hgt⟩ :=
    valid_above n (max (max L 11) (10000000*n)) (by omega)
  let R := l.prod
  let : NeZero R := ⟨hl.ne⟩
  have hc : R.primeFactors.card = n := by
    rw [show R = l.prod from rfl,hl.factors,List.toFinset_card_of_nodup hl.nd,hlen]
  have hp (p : ℕ) (h : p ∈ R.primeFactors) : max L 11 < p ∧ 10000000*n < p := by
    rw [show R = l.prod from rfl,hl.factors] at h
    exact max_lt_iff.mp (hgt p (List.mem_toFinset.mp h))
  have hr : 1 < R := by
    obtain ⟨p,hp'⟩ := Finset.card_pos.mp (by omega : 0 < R.primeFactors.card)
    exact (Nat.prime_of_mem_primeFactors hp').one_lt.trans_le
      (Nat.le_of_dvd (NeZero.pos R) (Nat.dvd_of_mem_primeFactors hp'))
  have hn' : 0 < (n:ℝ) := by exact_mod_cast (show 0 < n by omega)
  have hrich : Rich R.primeFactors := by
    refine ⟨fun p h => ⟨Nat.prime_of_mem_primeFactors h,by have := (hp p h).2; omega⟩,?_⟩
    calc
      _ ≤ ∑ _p ∈ R.primeFactors, 1/(10000000*(n:ℝ)) := by
        apply sum_le_sum
        intro p h
        exact one_div_le_one_div_of_le (by positivity) (by exact_mod_cast (hp p h).2.le)
      _ = 1/10000000 := by
        rw [sum_const,hc,nsmul_eq_mul]
        field_simp
      _ < _ := by norm_num
  refine ⟨R,hc,hr,hl.sq,fun p h => (hp p h).1,?_⟩
  intro B
  apply reverse_large_floor hr hl.odd hl.sq
    (fun p h => (le_max_right _ _).trans_lt (hp p h).1) B
  unfold swapRoot
  linarith only [(rich_floor hrich).1]

end FareyProfile.Seed
#print axioms FareyProfile.Seed.reversing_examples
