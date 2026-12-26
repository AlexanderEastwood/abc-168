import Mathlib

/-!
Multiplicative extension of arbitrary local factors to coprime moduli.
The local value at a prime depends on its full exponent.
-/

namespace CR

def factors (f : ℕ → ℕ → ℝ) (N : ℕ) := ∏ p ∈ N.primeFactors, f p (N.factorization p)

theorem factors_mul {m n : ℕ} (f : ℕ → ℕ → ℝ) (hm : 1 < m) (hn : 1 < n)
    (c : m.Coprime n) : factors f (m*n) = factors f m * factors f n := by
  have hm0 : m ≠ 0 := by omega
  have hn0 : n ≠ 0 := by omega
  have d := Finset.disjoint_left.mp c.disjoint_primeFactors
  unfold factors
  rw [Nat.primeFactors_mul hm0 hn0,Finset.prod_union c.disjoint_primeFactors,
      Nat.factorization_mul hm0 hn0]
  congr 1
  · apply Finset.prod_congr rfl
    intro p hp
    have z : n.factorization p = 0 := by
      rw [← Finsupp.notMem_support_iff,Nat.support_factorization]
      exact d hp
    rw [Finsupp.add_apply,z,add_zero]
  · apply Finset.prod_congr rfl
    intro p hp
    have z : m.factorization p = 0 := by
      rw [← Finsupp.notMem_support_iff,Nat.support_factorization]
      exact fun h => d h hp
    rw [Finsupp.add_apply,z,zero_add]

theorem factors_pow {p n : ℕ} (f : ℕ → ℕ → ℝ) (hp : p.Prime) (hn : 0 < n) :
    factors f (p^n) = f p n := by
  rw [factors,Nat.primeFactors_pow _ hn.ne', hp.primeFactors,Finset.prod_singleton,
    Nat.factorization_pow_self hp]

end CR

#print axioms CR.factors_mul
#print axioms CR.factors_pow
