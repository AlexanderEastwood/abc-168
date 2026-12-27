import FreshThree
import FlatMatch

/-! The common nonunit column witnesses strictness for adding 3 whenever
the flat density exceeds 27/28. This includes every prime power with base
at least 7. Several distinct primes can violate the density hypothesis. -/
noncomputable section
namespace FareyProfile
open FareyMoment.Digits Finset

theorem unmarked_three {N : ℕ} [NeZero N] (hn : 2 < N) (hodd : Odd N)
    (hc : Nat.Coprime 3 N) (h : 27/28 < flatDensity N) :
    distance N 3 < distance (3*N) 3 := by
  have hu : flatDensity N ≤ 1 := by
    apply prod_le_one₀ _ (fun p _ => sub_le_self 1 (sq_nonneg _))
    intro p hp
    have hl : (1:ℝ) ≤ p := by exact_mod_cast (Nat.prime_of_mem_primeFactors hp).pos
    have hr := one_div_le_one_div_of_le (by norm_num : (0:ℝ) < 1) hl
    nlinarith [show 0 ≤ 1/(p:ℝ) by positivity]
  obtain ⟨z,hz,hz'⟩ := matched_flat_all N (by omega) hodd
  refine (fresh_three hc hn).mpr ⟨z,?_⟩
  dsimp only
  rw [hz,hz']
  exact ⟨Or.inl (by linarith only [hu]),by linarith only [h],le_rfl⟩

theorem fresh_three_prime {N : ℕ} [NeZero N] (hp : N.Prime) (hl : 7 ≤ N) :
    distance N 3 < distance (3*N) 3 := by
  refine unmarked_three (by omega) (hp.odd_of_ne_two (by omega))
    ((Nat.coprime_primes Nat.prime_three hp).mpr (by omega)) ?_
  rw [flatDensity,hp.primeFactors,prod_singleton]
  have hl' : (7:ℝ) ≤ N := by exact_mod_cast hl
  have hr := one_div_le_one_div_of_le (by norm_num : (0:ℝ) < 7) hl'
  nlinarith [show 0 ≤ 1/(N:ℝ) by positivity]

theorem fresh_three_prime_pow {p a : ℕ} [NeZero p] (hp : p.Prime) (hl : 7 ≤ p)
    (ha : 0 < a) : distance (p^a) 3 < distance (3*p^a) 3 := by
  have hpow := Nat.le_self_pow ha.ne' p
  refine unmarked_three (by omega) ((hp.odd_of_ne_two (by omega)).pow)
    (((Nat.coprime_primes Nat.prime_three hp).mpr (by omega)).pow_right a) ?_
  rw [flatDensity,Nat.primeFactors_pow p ha.ne',hp.primeFactors,prod_singleton]
  have hl' : (7:ℝ) ≤ p := by exact_mod_cast hl
  have hr := one_div_le_one_div_of_le (by norm_num : (0:ℝ) < 7) hl'
  nlinarith [show 0 ≤ 1/(p:ℝ) by positivity]

theorem flat_no_seven_counterexample :
    Odd (17017:ℕ) ∧ Nat.Coprime 3 17017 ∧ ¬ 5 ∣ (17017:ℕ) ∧ flatDensity 17017 < 27/28 := by
  refine ⟨⟨8508,rfl⟩,by decide,by decide,?_⟩
  have ht : (17017:ℕ).primeFactors = {7,11,13,17} := by decide +kernel
  rw [flatDensity,ht]
  norm_num

end FareyProfile
#print axioms FareyProfile.unmarked_three
#print axioms FareyProfile.fresh_three_prime
#print axioms FareyProfile.fresh_three_prime_pow
#print axioms FareyProfile.flat_no_seven_counterexample
