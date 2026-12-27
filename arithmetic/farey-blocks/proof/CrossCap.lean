import AllOdd

/-!
The two neighboring levels use precisely the same support. Each is
kept by odd reduction above the common threshold 19/2. In particular
there is no exceptional removal of 3, since the levels have no factor 5.
-/
noncomputable section
namespace FareyProfile
open Finset

def swapBase (T : ℕ) := 3*7^6*11^6*T
def swapLeft (T : ℕ) := 3*7^7*11^6*T
def swapRight (T : ℕ) := 3*7^6*11^7*T

private theorem swap_support {T i j : ℕ} (ht : 0 < T) (hi : 0 < i) (hj : 0 < j) :
    (3*7^i*11^j*T).primeFactors = insert 3 (insert 7 (insert 11 T.primeFactors)) := by
  have h7 : Nat.Prime 7 := by decide
  have h11 : Nat.Prime 11 := by decide
  rw [mul_assoc (3*7^i),mul_assoc 3,Nat.primeFactors_mul (by decide) (by positivity),
    Nat.primeFactors_mul (by positivity) (by positivity),Nat.primeFactors_mul (by positivity) ht.ne',
    Nat.primeFactors_pow 7 hi.ne',Nat.primeFactors_pow 11 hj.ne',
    Nat.prime_three.primeFactors,h7.primeFactors,h11.primeFactors,
    singleton_union,singleton_union,singleton_union]

theorem swap_floor {T : ℕ} (ht : 0 < T) (htail : ∀ p ∈ T.primeFactors, 11 < p) :
    floorDensity (swapBase T) =
      (16/27)*baseWeight (1/7)*baseWeight (1/11)*floorDensity T := by
  have h3 : 3 ∉ T.primeFactors := fun h => (by decide : ¬ 11 < 3) (htail 3 h)
  have h7 : 7 ∉ T.primeFactors := fun h => (by decide : ¬ 11 < 7) (htail 7 h)
  have h11 : 11 ∉ T.primeFactors := fun h => lt_irrefl _ (htail 11 h)
  rw [swapBase,floorDensity,swap_support ht (by decide) (by decide),
    prod_insert (by simp [h3]),prod_insert (by simp [h7]),prod_insert h11]
  norm_num [floorDensity,baseWeight]
  ring

private theorem swap_exp_le {T i j : ℕ} (ht : 0 < T) (hsq : Squarefree T)
    (htail : ∀ p ∈ T.primeFactors, 11 < p) (hi : i ≤ 7) (hj : j ≤ 7) (p : ℕ) :
    (3*7^i*11^j*T).factorization p ≤ 7 := by
  have h7 : Nat.Prime 7 := by decide
  have h11 : Nat.Prime 11 := by decide
  have hh := hsq.natFactorization_le_one p
  have h0 (q : ℕ) (hq : q.Prime) (hl : q ≤ 11) : T.factorization q = 0 :=
    Nat.factorization_eq_zero_of_not_dvd fun h =>
      hl.not_gt (htail q (Nat.mem_primeFactors.mpr ⟨hq,h,ht.ne'⟩))
  rw [Nat.factorization_mul (by positivity) ht.ne',Nat.factorization_mul (by positivity)
    (by positivity),Nat.factorization_mul (by decide) (by positivity)]
  simp only [Nat.factorization_pow,Nat.prime_three.factorization,h7.factorization,h11.factorization,
    Finsupp.add_apply,Finsupp.smul_apply,smul_eq_mul]
  by_cases h : p = 7
  · subst p
    simpa [Finsupp.single_apply,h0 7 h7 (by decide)] using hi
  by_cases h' : p = 11
  · subst p
    simpa [Finsupp.single_apply,h0 11 h11 (by decide)] using hj
  simp only [Finsupp.single_eq_of_ne h,Finsupp.single_eq_of_ne h',mul_zero,add_zero]
  by_cases h3 : p = 3
  · subst p
    simp only [Finsupp.single_eq_same]
    omega
  rw [Finsupp.single_eq_of_ne h3]
  omega

private theorem swap_fixed {T i j : ℕ} (ht : 0 < T) (hsq : Squarefree T)
    (htail : ∀ p ∈ T.primeFactors, 11 < p) (hz : 19/2 < 2/floorDensity (swapBase T))
    (hi : 0 < i) (hi' : i ≤ 7) (hj : 0 < j) (hj' : j ≤ 7) :
    oddReduction (3*7^i*11^j*T) = 3*7^i*11^j*T := by
  let n := 3*7^i*11^j*T
  have hn : 0 < n := by unfold n; positivity
  have hn5 : ¬ 5 ∣ n := by
    intro h
    have hm := Nat.mem_primeFactors.mpr ⟨(by decide : Nat.Prime 5),h,hn.ne'⟩
    unfold n at hm
    rw [swap_support ht hi hj] at hm
    have h5 : 5 ∉ T.primeFactors := fun h' => (by decide : ¬ 11 < 5) (htail 5 h')
    simp [h5] at hm
  have hcut : ¬ cutThree n := fun h =>
    hn5 (dvd_trans h.2.2.1 (Nat.div_dvd_of_dvd h.1))
  have hf : floorDensity n = floorDensity (swapBase T) := by
    rw [show n = 3*7^i*11^j*T from rfl,swapBase,floorDensity,floorDensity,
      swap_support ht hi hj,swap_support ht (by decide) (by decide)]
  have htrunc (p : ℕ) : truncExp n p = n.factorization p := by
    have hu : capOffset n p ≤ 7/2 := by
      unfold capOffset
      split
      · norm_num
      exact (offset_bounds _).2
    have hb : 6 < firstCap (floorDensity n) (capOffset n p) := by
      rw [lt_firstCap (floor_bounds n).1 (by decide),← lt_div_iff₀ (floor_bounds n).1,hf]
      push_cast
      linarith only [hz,hu]
    exact min_eq_left ((swap_exp_le ht hsq htail hi' hj' p).trans hb)
  change oddReduction n = n
  rw [oddReduction,ite_eq_right hcut,reduced]
  simp only [htrunc]
  exact (Nat.prod_primeFactors_pow_factorization hn.ne').symm

theorem swap_retained {T : ℕ} (ht : 0 < T) (hsq : Squarefree T)
    (htail : ∀ p ∈ T.primeFactors, 11 < p) (hz : 19/2 < 2/floorDensity (swapBase T)) :
    oddReduction (swapLeft T) = swapLeft T ∧ oddReduction (swapRight T) = swapRight T :=
  ⟨swap_fixed (i:=7) (j:=6) ht hsq htail hz (by decide) (by decide) (by decide) (by decide),
   swap_fixed (i:=6) (j:=7) ht hsq htail hz (by decide) (by decide) (by decide) (by decide)⟩

end FareyProfile
#print axioms FareyProfile.swap_floor
#print axioms FareyProfile.swap_retained
