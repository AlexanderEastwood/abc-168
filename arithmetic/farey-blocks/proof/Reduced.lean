import FirstCap
import CapSupport

/-! Truncate each exponent at its first plateau. Positive caps leave
every prime in the support, including those originally of exponent one. -/
noncomputable section
namespace FareyProfile

def truncExp (n p : ℕ) : ℕ :=
  min (n.factorization p) (firstCap (floorDensity n) (capOffset n p))

def reduced (n : ℕ) := ∏ p ∈ n.primeFactors, p ^ truncExp n p

theorem reduced_pos (n : ℕ) : 0 < reduced n :=
  Finset.prod_pos fun _ hp => pow_pos (Nat.prime_of_mem_primeFactors hp).pos _

private def cappedFactors (n : ℕ) : ℕ →₀ ℕ where
  support := n.primeFactors
  toFun := truncExp n
  mem_support_toFun p := by
    rw [← Nat.support_factorization,Finsupp.mem_support_iff,truncExp]
    have h := firstCap_pos (floorDensity n) (capOffset n p)
    omega

private theorem reduced_factors (n : ℕ) : (reduced n).factorization = cappedFactors n :=
  Nat.factorization_prod_pow_eq_self (f := cappedFactors n) fun _ hp =>
    Nat.prime_of_mem_primeFactors (n := n) hp

theorem reduced_factor (n p : ℕ) : (reduced n).factorization p = truncExp n p := by
  rw [reduced_factors]
  rfl

theorem reduced_support (n : ℕ) : (reduced n).primeFactors = n.primeFactors := by
  rw [← Nat.support_factorization,reduced_factors]
  rfl

theorem reduced_dvd {n : ℕ} (hn : 0 < n) : reduced n ∣ n := by
  apply (Nat.factorization_le_iff_dvd (reduced_pos n).ne' hn.ne').mp
  intro p
  rw [reduced_factor]
  exact min_le_left _ _

end FareyProfile
#print axioms FareyProfile.reduced_pos
#print axioms FareyProfile.reduced_factor
#print axioms FareyProfile.reduced_support
#print axioms FareyProfile.reduced_dvd
