import SingleSign
import SparseStability
import TargetPrime

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

open Filter Topology

theorem before_sign {S : ℕ} (hs : 0 < S) (ho : Odd S)
    (ht : ∀ q ∈ S.primeFactors, 11 < q)
    (hl : 19/2 < swapScore S) (hu : swapScore S < swapRoot) : 0 < swapGap S := by
  have hz : swapScore S ≤ 12 := hu.le.trans (by unfold swapRoot; norm_num)
  let : NeZero S := ⟨hs.ne'⟩
  rw [swapGap,swap_difference ho ht hz]
  refine mul_pos (gap_factor _).1 (sign_strict ho
    (fun p h => by have := ht p h; omega) _ (kernel_zero hz) ?_ ?_)
  · intro t ht'
    rw [kernel_diag,sub_nonneg]
    exact swap_arm_nonneg ht' (hu.le.trans (le_mul_of_one_le_right
      (by norm_num [swapRoot]) ht'))
  · rw [kernel_diag,sub_pos]
    exact swap_arm_before le_rfl (by simpa only [mul_one,swapScore] using hl)
      (by simpa only [mul_one,swapScore] using hu)

theorem prime_shift {p S : ℕ} (hp : p.Prime) (hl : 11 < p) (hs : 0 < S)
    (ht : ∀ q ∈ S.primeFactors, p < q) :
    p.Coprime S ∧ (∀ q ∈ (p*S).primeFactors, 11 < q) ∧
      swapScore (p*S) = swapScore S / baseWeight (1/(p:ℝ)) := by
  have hc := hp.coprime_iff_not_dvd.mpr (fun h =>
    lt_irrefl p (ht p (Nat.mem_primeFactors.mpr ⟨hp,h,hs.ne'⟩)))
  have hS (q : ℕ) (hq : q ∈ S.primeFactors) := hl.trans (ht q hq)
  have hPS (q : ℕ) (hq : q ∈ (p*S).primeFactors) : 11 < q := by
    rw [Nat.primeFactors_mul hp.ne_zero hs.ne',hp.primeFactors,singleton_union] at hq
    exact (mem_insert.mp hq).elim (fun he => by omega) (hS q)
  refine ⟨hc,hPS,?_⟩
  have h := floorDensity_mul hp (by decide : 0 < 1) hs hc
  rw [pow_one] at h
  rw [swapScore,swapScore,swap_floor (Nat.mul_pos hp.pos hs) hPS,
    swap_floor hs hS,h,div_div]
  ring

theorem subsequent_sign {p S : ℕ} [NeZero S] (hp : p.Prime) (hl : 11 < p) (ho : Odd S)
    (ht : ∀ q ∈ S.primeFactors, p < q) (hu : swapScore (p*S) < 12)
    (hg : signAvg S (foldPrime p (swapKernel (swapScore (p*S)))) < 0) :
    swapGap (p*S) < 0 := by
  obtain ⟨hc,hPS,_⟩ := prime_shift hp hl (NeZero.pos _) ht
  let : NeZero p := ⟨hp.ne_zero⟩
  rw [swapGap,swap_difference ((hp.odd_of_ne_two (by omega)).mul ho) hPS hu.le]
  apply mul_neg_of_pos_of_neg (gap_factor _).1
  have h := sign_sparse hp (by omega) (by decide : 0 < 1) ho
    (by simpa only [pow_one] using hc : Nat.Coprime (p^1) S) _ (kernel_zero hu.le)
  simpa only [pow_one,swapScore] using h.trans_lt hg

end FareyProfile
#print axioms FareyProfile.before_sign
#print axioms FareyProfile.prime_shift
#print axioms FareyProfile.subsequent_sign

