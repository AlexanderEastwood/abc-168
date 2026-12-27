import LowMark
import FlatMatch

/-! In the absence of 2, 3 and 5, Bernoulli's inequality bounds
each base factor by the twelfth power of the flat factor at primes
at least 11. A single correction of 13/12 covers the prime 7. -/
noncomputable section
namespace FareyProfile
open Finset

private theorem seven_or_large {N : ℕ} (ho : Odd N) (hc : Nat.Coprime 3 N)
    (hf : ¬ 5 ∣ N) (p : ℕ) (h : p ∈ N.primeFactors) : p = 7 ∨ 11 ≤ p := by
  obtain ⟨hp,hd,_⟩ := Nat.mem_primeFactors.mp h
  obtain ⟨j,hj⟩ := ho.of_dvd_nat hd
  have h3 : p ≠ 3 := fun he => Nat.prime_three.coprime_iff_not_dvd.mp hc (he ▸ hd)
  have h5 : p ≠ 5 := fun he => hf (he ▸ hd)
  have h9 : p ≠ 9 := fun he => (by decide : ¬ Nat.Prime 9) (he ▸ hp)
  have := hp.two_le
  omega

private theorem flat_range {p : ℕ} (hp : p.Prime) :
    0 ≤ 1-1/(p:ℝ) ∧ 0 ≤ 1-(1/(p:ℝ))^2 := by
  have hp' : (1:ℝ) ≤ p := by exact_mod_cast hp.pos
  have h := one_div_le_one_div_of_le (by norm_num : (0:ℝ) < 1) hp'
  have : 0 ≤ 1/(p:ℝ) := by positivity
  constructor <;> nlinarith

private theorem factor_large {r : ℝ} (hr : 0 ≤ r) (hu : r ≤ 1/11) :
    (1-r) ≤ (1-r^2)^11 := by
  have h := one_add_mul_le_pow (show -2 ≤ -(r^2) by nlinarith) 11
  rw [sub_eq_add_neg 1 (r^2)]
  refine le_trans ?_ h
  norm_num
  nlinarith

theorem floor_le_flat_pow {N : ℕ} (ho : Odd N) (hc : Nat.Coprime 3 N) (hf : ¬ 5 ∣ N) :
    floorDensity N ≤ (13/12)*(flatDensity N)^12 := by
  let f (p : ℕ) : ℝ := if p = 7 then 13/12 else 1
  have hf' : (∏ p ∈ N.primeFactors, f p) ≤ 13/12 := by
    unfold f
    rw [prod_ite_eq' N.primeFactors 7 (fun _ => (13/12:ℝ))]
    split <;> norm_num
  have hl : lowProd N.primeFactors ≤ (13/12)*(flatDensity N)^11 := by
    calc
      _ ≤ ∏ p ∈ N.primeFactors, (f p * (1-(1/(p:ℝ))^2)^11) := by
        apply prod_le_prod₀ (fun p h => (flat_range (Nat.prime_of_mem_primeFactors h)).1)
        intro p h
        rcases seven_or_large ho hc hf p h with rfl | h11
        · norm_num [f]
        · rw [show f p = 1 from ite_eq_right (by omega : p ≠ 7),one_mul]
          exact factor_large (by positivity)
            (one_div_le_one_div_of_le (by norm_num) (by exact_mod_cast h11))
      _ = (∏ p ∈ N.primeFactors, f p)*(flatDensity N)^11 := by
        rw [prod_mul_distrib,prod_pow,flatDensity]
      _ ≤ _ := mul_le_mul_of_nonneg_right hf' (pow_nonneg
        (le_trans (by norm_num) (flat_seven N ho)) _)
  rw [floor_eq_flat_low]
  refine (mul_le_mul_of_nonneg_left hl (le_trans (by norm_num) (flat_seven N ho))).trans_eq ?_
  ring

theorem flat_five_iff {N : ℕ} (hn : 2 < N) (ho : Odd N) (hc : Nat.Coprime 3 N)
    (hs : ∀ p ∈ N.primeFactors, 1 ≤ (8/27)*floorDensity N*(9/2+markExtra N p)) :
    flatDensity N ≤ 27/28 ↔ 5 ∣ N := by
  constructor
  · intro hC
    by_contra hf
    have hF : floorDensity N < 27/38 := by
      refine (floor_le_flat_pow ho hc hf).trans_lt ?_
      refine (mul_le_mul_of_nonneg_left
        (pow_le_pow_left₀ (le_trans (by norm_num) (flat_seven N ho)) hC 12)
        (by norm_num : (0:ℝ) ≤ 13/12)).trans_lt ?_
      norm_num
    obtain ⟨p,hp,hd⟩ := Nat.exists_prime_and_dvd (by omega : N ≠ 1)
    have h : p ∈ N.primeFactors := Nat.mem_primeFactors.mpr ⟨hp,hd,by omega⟩
    have h5 : (5:ℝ) ≤ p := by
      have := seven_or_large ho hc hf p h
      exact_mod_cast (by omega : 5 ≤ p)
    have hm : markExtra N p ≤ 1/4 := by
      unfold markExtra
      split
      · norm_num
      exact one_div_le_one_div_of_le (by norm_num) (by linarith)
    have hpos : 0 ≤ floorDensity N := prod_nonneg fun q hq =>
      let hq' := flat_range (Nat.prime_of_mem_primeFactors hq)
      mul_nonneg hq'.2 hq'.1
    have hw := mul_le_mul_of_nonneg_left (add_le_add_right hm (9/2))
      (show 0 ≤ (8/27)*floorDensity N by positivity)
    linarith only [hs p h,hw,hF]
  · intro hd
    have h : 5 ∈ N.primeFactors := Nat.mem_primeFactors.mpr ⟨by decide,hd,by omega⟩
    have hle : (∏ p ∈ N.primeFactors.erase 5, (1-(1/(p:ℝ))^2)) ≤ 1 := by
      apply prod_le_one₀ _ (fun p _ => sub_le_self 1 (sq_nonneg _))
      intro q hq
      exact (flat_range (Nat.prime_of_mem_primeFactors (mem_erase.mp hq).2)).2
    rw [flatDensity,← mul_prod_erase N.primeFactors (fun p => 1-(1/(p:ℝ))^2) h]
    exact (mul_le_mul_of_nonneg_left hle (by norm_num : 0 ≤ 1-(1/((5:ℕ):ℝ))^2)).trans
      (by norm_num)

end FareyProfile
#print axioms FareyProfile.floor_le_flat_pow
#print axioms FareyProfile.flat_five_iff
