import PairSmall

/-! A lower bound on the cardinality of any obstruction for the 7/17 comparison. -/
namespace FareyProfile.Vary.Small

theorem at_least_three {R B : ℕ} (hr : 1 < R) (hs : Squarefree R)
    (hp : ∀ p ∈ R.primeFactors, 17 < p) (hb : ¬ Reverses swap R B) :
    3 ≤ R.primeFactors.card := by
  have prod := Nat.prod_primeFactors_of_squarefree hs
  by_contra! h
  have cases : R.primeFactors.card = 0 ∨ R.primeFactors.card = 1 ∨
      R.primeFactors.card = 2 := by omega
  rcases cases with he|he|he
  · rw [Finset.card_eq_zero.mp he,Finset.prod_empty] at prod
    omega
  · obtain ⟨r,heq⟩ := Finset.card_eq_one.mp he
    have hm : r ∈ R.primeFactors := by simp [heq]
    rw [heq,Finset.prod_singleton] at prod
    apply hb
    rw [← prod]
    exact one_reverses (Nat.prime_of_mem_primeFactors hm) (hp _ hm) B
  obtain ⟨r,s,hne,heq⟩ := Finset.card_eq_two.mp he
  have hm : r ∈ R.primeFactors := by simp [heq]
  have hn : s ∈ R.primeFactors := by simp [heq]
  have h1 := Nat.prime_of_mem_primeFactors hm
  have h2 := Nat.prime_of_mem_primeFactors hn
  rw [heq,Finset.prod_pair hne] at prod
  apply hb
  rw [← prod]
  rcases lt_or_gt_of_ne hne with hl|hl
  · exact two_reverses h1 h2 (hp _ hm) hl B
  rw [Nat.mul_comm r s]
  exact two_reverses h2 h1 (hp _ hn) hl B

end FareyProfile.Vary.Small
#print axioms FareyProfile.Vary.Small.at_least_three
