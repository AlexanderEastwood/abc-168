import LeastDivisor
import ThreeCriterion
import FlatFive

/-! A formula involving only the arithmetic of a supplied positive odd
level decides the complete set of divisors preserving the third-step
distance. In the exceptional case even the prime 3 may be discarded. -/
noncomputable section
namespace FareyProfile

def threeTest (N : ℕ) : Prop :=
  5 ∣ N ∧ ∀ p ∈ N.primeFactors, 1 ≤ (8/27)*floorDensity N*(9/2+markExtra N p)

def cutThree (n : ℕ) : Prop := 3 ∣ n ∧ ¬ 9 ∣ n ∧ threeTest (n/3)

def oddReduction (n : ℕ) : ℕ := by
  classical
  exact if cutThree n then ∏ p ∈ (n/3).primeFactors, p else reduced n

theorem three_test {N : ℕ} (hn : 0 < N) (ho : Odd N) (hc : Nat.Coprime 3 N) :
    walk3 N = walk3 (3*N) ↔ threeTest N := by
  by_cases h : N = 1
  · subst N
    rw [mul_one,walk3_one]
    exact iff_of_false (walk3_prime_pos Nat.prime_three (by decide)).ne
      (fun h => (by decide : ¬ 5 ∣ 1) h.1)
  have h2 : 2 < N := by obtain ⟨k,hk⟩ := ho; omega
  let : NeZero N := ⟨hn.ne'⟩
  rw [walk3_eq,walk3_eq,three_criterion h2 ho hc]
  exact ⟨fun h => ⟨(flat_five_iff h2 ho hc h.2).mp h.1,h.2⟩,
    fun h => ⟨(flat_five_iff h2 ho hc h.2).mpr h.1,h.2⟩⟩

theorem cutThree_iff {n : ℕ} (hn : 0 < n) (ho : Odd n) : cutThree n ↔ dropsThree n := by
  unfold cutThree dropsThree
  refine and_congr_right fun h3 => and_congr_right fun h9 => ?_
  have hc := Nat.prime_three.coprime_iff_not_dvd.mpr
    (show ¬ 3 ∣ n/3 from fun hd => h9 ((Nat.dvd_div_iff_mul_dvd h3).mp hd))
  have hd := Nat.div_dvd_of_dvd h3
  have h := three_test (Nat.pos_of_dvd_of_pos hd hn) (ho.of_dvd_nat hd) hc
  rw [Nat.mul_div_cancel' h3] at h
  exact h.symm

theorem threeTest_radical {N : ℕ} (hn : 0 < N) (hc : Nat.Coprime 3 N)
    (ht : threeTest N) : reduced N = ∏ p ∈ N.primeFactors, p := by
  have hf := ht.2 5 (Nat.mem_primeFactors.mpr ⟨by decide,ht.1,hn.ne'⟩)
  have he : markExtra N 5 ≤ 1/4 := by unfold markExtra; split <;> norm_num
  have hb := mul_le_mul_of_nonneg_left he (floor_bounds N).1.le
  have hcap : firstCap (floorDensity N) 2 ≤ 1 :=
    (firstCap_le (floor_bounds N).1 (by decide : 0 < 1)).mpr (by push_cast; linarith)
  have h3 := Nat.prime_three.coprime_iff_not_dvd.mp hc
  apply Finset.prod_congr rfl
  intro p hp
  have hpos : 0 < N.factorization p := by
    rw [← Nat.support_factorization] at hp
    exact Nat.pos_of_ne_zero (Finsupp.mem_support_iff.mp hp)
  have hoff : capOffset N p = 2 := by simp [capOffset,liftOffset,h3]
  have hcap' := Nat.le_antisymm hcap (firstCap_pos _ _)
  rw [truncExp,hoff,hcap',min_eq_right hpos,pow_one]

theorem oddReduction_eq {n : ℕ} (hn : 0 < n) (ho : Odd n) : oddReduction n = leastLevel n := by
  unfold oddReduction leastLevel
  by_cases h : cutThree n
  · rw [ite_eq_left h,ite_eq_left ((cutThree_iff hn ho).mp h)]
    have hc := Nat.prime_three.coprime_iff_not_dvd.mpr
      (show ¬ 3 ∣ n/3 from fun hd => h.2.1 ((Nat.dvd_div_iff_mul_dvd h.1).mp hd))
    exact (threeTest_radical (Nat.pos_of_dvd_of_pos (Nat.div_dvd_of_dvd h.1) hn) hc h.2.2).symm
  rw [ite_eq_right h,ite_eq_right (mt (cutThree_iff hn ho).mpr h)]

theorem oddReduction_spec {n : ℕ} (hn : 0 < n) (ho : Odd n) :
    0 < oddReduction n ∧ oddReduction n ∣ n ∧ walk3 (oddReduction n) = walk3 n ∧
      oddReduction (oddReduction n) = oddReduction n := by
  have h := leastLevel_dvd hn
  rw [oddReduction_eq hn ho,oddReduction_eq (leastLevel_pos n) (ho.of_dvd_nat h)]
  exact ⟨leastLevel_pos n,h,leastLevel_eq hn ho,leastLevel_idem hn ho⟩

theorem all_odd_divisors {d n : ℕ} [NeZero d] [NeZero n] (ho : Odd n) (hd : d ∣ n) :
    distance d 3 = distance n 3 ↔ oddReduction n ∣ d := by
  rw [oddReduction_eq (NeZero.pos n) ho,← leastLevel_iff (NeZero.pos n) ho hd,walk3_eq,walk3_eq]

theorem comparable_iff {d n : ℕ} [NeZero d] [NeZero n] (ho : Odd n) (hd : d ∣ n) :
    distance d 3 = distance n 3 ↔ oddReduction d = oddReduction n := by
  rw [oddReduction_eq (NeZero.pos d) (ho.of_dvd_nat hd),oddReduction_eq (NeZero.pos n) ho,
    ← leastLevel_comparable (NeZero.pos n) ho hd,walk3_eq,walk3_eq]

theorem same_reduction {m n : ℕ} [NeZero m] [NeZero n] (hm : Odd m) (hn : Odd n)
    (he : oddReduction m = oddReduction n) : distance m 3 = distance n 3 := by
  have h₁ := (oddReduction_spec (NeZero.pos m) hm).2.2.1
  have h₂ := (oddReduction_spec (NeZero.pos n) hn).2.2.1
  rw [he,h₂,walk3_eq,walk3_eq] at h₁
  exact h₁.symm

end FareyProfile
#print axioms FareyProfile.three_test
#print axioms FareyProfile.cutThree_iff
#print axioms FareyProfile.threeTest_radical
#print axioms FareyProfile.oddReduction_eq
#print axioms FareyProfile.oddReduction_spec
#print axioms FareyProfile.all_odd_divisors
#print axioms FareyProfile.comparable_iff
#print axioms FareyProfile.same_reduction
