import CapSupport
import FirstCap

/-! Rephrase the prime-lift test as an edge from n to p*n. The total
function below is used to carry out induction without dependent casts.
All comparisons explicitly assume nonzero moduli. -/
noncomputable section
namespace FareyProfile

def walk3 (n : ℕ) : ℝ :=
  if h : n = 0 then 0 else
    let _ : NeZero n := ⟨h⟩
    distance n 3

theorem walk3_eq (n : ℕ) [NeZero n] : walk3 n = distance n 3 := by
  rw [walk3,dite_eq_right (NeZero.ne n)]

theorem repeated_floor {p n : ℕ} (hp : p.Prime) (hn : 0 < n) (hd : p ∣ n) :
    floorDensity (p*n) = floorDensity n := by
  have h : p ∈ n.primeFactors := Nat.mem_primeFactors.mpr ⟨hp,hd,hn.ne'⟩
  simp only [floorDensity,Nat.primeFactors_mul hp.ne_zero hn.ne',hp.primeFactors,
    Finset.singleton_union,Finset.insert_eq_of_mem h]

theorem repeated_exp {p n : ℕ} (hp : p.Prime) (hn : 0 < n) :
    (p*n).factorization p = n.factorization p + 1 := by
  rw [Nat.factorization_mul hp.ne_zero hn.ne',Finsupp.add_apply,hp.factorization_self,add_comm]

theorem repeated_cap {p n : ℕ} (hp : p.Prime) (hn : 0 < n) (ho : Odd n) (hd : p ∣ n) :
    walk3 n ≤ walk3 (p*n) ∧
    (walk3 n = walk3 (p*n) ↔
      firstCap (floorDensity n) (capOffset n p) ≤ n.factorization p) := by
  obtain ⟨e,N,h,rfl⟩ := Nat.exists_eq_pow_mul_and_not_dvd hn.ne' p hp.ne_one
  have he : 0 < e := Nat.pos_of_ne_zero fun hz => h (by simpa [hz] using hd)
  have hN : 0 < N := Nat.pos_of_ne_zero fun hz => by simp [hz] at hn
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero N := ⟨hN.ne'⟩
  have hodd := ho.of_dvd_nat hd
  have hp' : 2 < p := by
    have := hp.two_le
    rw [Nat.odd_iff] at hodd
    omega
  have cop := hp.coprime_iff_not_dvd.mpr h
  have hf : floorDensity (p^e*N) = floorDensity (p*N) := by
    have h₁ := floorDensity_mul hp (show 0 < 1 by decide) hN cop
    rw [pow_one] at h₁
    rw [floorDensity_mul hp he hN cop,h₁]
  have hv : (p^e*N).factorization p = e := by
    rw [Nat.factorization_mul (pow_ne_zero _ hp.ne_zero) hN.ne',Finsupp.add_apply,
      Nat.factorization_pow, Finsupp.smul_apply,hp.factorization_self,
      Nat.factorization_eq_zero_of_not_dvd h]
    simp
  rw [← mul_assoc,← pow_succ',walk3_eq,walk3_eq,hv,hf,offset_peel hp cop]
  exact ⟨power_monotone hp he hp' cop,product_tie_firstCap hp hp' he cop (Nat.odd_mul.mp ho).2⟩

theorem tie_offset {p n : ℕ} (hp : p.Prime) (hn : 0 < n) (ho : Odd n) (hd : p ∣ n)
    (ht : walk3 n = walk3 (p*n)) (q : ℕ) : capOffset (p*n) q = capOffset n q := by
  apply offset_stable hp _ q
  by_cases h : p = 3
  · subst p
    right
    have hcap := (repeated_cap hp hn ho hd).2.mp ht
    have hl : 1 < firstCap (floorDensity n) (capOffset n 3) := by
      rw [lt_firstCap (floor_bounds _).1 (by decide)]
      norm_num [capOffset]
      exact three_small hn hd
    exact (Nat.prime_three.pow_dvd_iff_le_factorization (k := 2) hn.ne').mpr (hl.trans_le hcap)
  exact Or.inl h

end FareyProfile
#print axioms FareyProfile.walk3_eq
#print axioms FareyProfile.repeated_floor
#print axioms FareyProfile.repeated_exp
#print axioms FareyProfile.repeated_cap
#print axioms FareyProfile.tie_offset
