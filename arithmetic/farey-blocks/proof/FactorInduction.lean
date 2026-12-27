import Mathlib

/-! Induction over the distinct prime powers of a positive odd level
and the corresponding decomposition of sums over prime divisors. -/

namespace FareyProfile

theorem odd_induction {P : ℕ → Prop} (unit : P 1)
    (cons : ∀ (p e m : ℕ), p.Prime → 2 < p → 0 < e → 0 < m → Odd m →
      Nat.Coprime (p^e) m → P m → P (p^e*m))
    (n : ℕ) (hn : 0 < n) (ho : Odd n) : P n := by
  refine Nat.recOnPrimePow (motive := fun k => 0 < k → Odd k → P k)
    (fun h => (lt_irrefl _ h).elim) (fun _ _ => unit) ?_ n hn ho
  intro m p e hp hnd he ih hpos hodd
  obtain ⟨hpow,hm⟩ := Nat.odd_mul.mp hodd
  have hpm : Odd p := hpow.of_dvd_nat (dvd_pow_self p he.ne')
  have hlarge : 2 < p := by
    have h2 := hp.two_le
    rw [Nat.odd_iff] at hpm
    omega
  have hmpos : 0 < m := by
    by_contra! h
    rw [Nat.eq_zero_of_le_zero h, mul_zero] at hpos
    exact (lt_irrefl _ hpos).elim
  exact cons p e m hp hlarge he hmpos hm
    ((Nat.coprime_pow_left_iff he p m).mpr (hp.coprime_iff_not_dvd.mpr hnd))
    (ih hmpos hm)

theorem prime_sum {p e m : ℕ} (hp : p.Prime) (he : 0 < e) (hm : 0 < m)
    (hc : Nat.Coprime (p^e) m) (f : ℕ → ℝ) :
    (∑ k ∈ (p^e*m).primeFactors, f k) = f p + ∑ k ∈ m.primeFactors, f k := by
  have hnd := hp.coprime_iff_not_dvd.mp ((Nat.coprime_pow_left_iff he p m).mp hc)
  have hnot : p ∉ m.primeFactors := fun h => hnd (Nat.mem_primeFactors.mp h).2.1
  rw [Nat.primeFactors_mul (pow_ne_zero e hp.ne_zero) hm.ne',
    Nat.primeFactors_pow p he.ne', hp.primeFactors, Finset.singleton_union,
    Finset.sum_insert hnot]

end FareyProfile

#print axioms FareyProfile.odd_induction
#print axioms FareyProfile.prime_sum
