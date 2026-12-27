import Plateau

/-! Removing the factor being lifted leaves only the 3-adic class
of the remaining modulus. Once 9 divides the modulus this class
is stable under all subsequent prime multiplications. -/
noncomputable section
namespace FareyProfile

def capOffset (n p : ℕ) : ℝ := if p = 3 then 2 else liftOffset n

private theorem liftOffset_coprime {a : ℕ} (h : Nat.Coprime 3 a) (n : ℕ) :
    liftOffset (a*n) = liftOffset n := by
  have h9 : Nat.Coprime 9 a := h.pow_left 2
  simp only [liftOffset,h.dvd_mul_left,h9.dvd_mul_left]

theorem offset_peel {p N e : ℕ} (hp : p.Prime) (cop : p.Coprime N) :
    capOffset (p^e*N) p = liftOffset N := by
  by_cases h : p = 3
  · subst p
    simp [capOffset,liftOffset,Nat.prime_three.coprime_iff_not_dvd.mp cop]
  rw [capOffset,ite_eq_right h]
  exact liftOffset_coprime (((Nat.coprime_primes hp Nat.prime_three).mpr h).symm.pow_right e) N

theorem offset_stable {p n : ℕ} (hp : p.Prime) (h : p ≠ 3 ∨ 9 ∣ n) (q : ℕ) :
    capOffset (p*n) q = capOffset n q := by
  have hl : liftOffset (p*n) = liftOffset n := by
    rcases h with h | h
    · exact liftOffset_coprime ((Nat.coprime_primes hp Nat.prime_three).mpr h).symm n
    · have h3 : 3 ∣ n := dvd_trans (by decide : 3 ∣ 9) h
      simp [liftOffset,h3,h,dvd_mul_of_dvd_right h3 p,dvd_mul_of_dvd_right h p]
  simp only [capOffset,hl]

theorem three_small {n : ℕ} (hn : 0 < n) (h3 : 3 ∣ n) :
    3 * floorDensity n < 2 := by
  obtain ⟨k,m,h,rfl⟩ := Nat.exists_eq_pow_mul_and_not_dvd hn.ne' 3 (by decide)
  have hk : 0 < k := Nat.pos_of_ne_zero (fun hk => h (by simpa [hk] using h3))
  have hm : 0 < m := (Nat.mul_pos_iff_of_pos_left (by positivity : 0 < 3^k)).mp hn
  rw [floorDensity_mul Nat.prime_three hk hm (Nat.prime_three.coprime_iff_not_dvd.mpr h)]
  have ha : 0 ≤ alpha m := Finset.sum_nonneg (fun _ _ => by positivity)
  have hb : floorDensity m ≤ 1 :=
    (floor_bounds m).2.trans (Real.exp_le_one_iff.mpr (neg_nonpos.mpr ha))
  norm_num [baseWeight]
  linarith

end FareyProfile
#print axioms FareyProfile.offset_peel
#print axioms FareyProfile.offset_stable
#print axioms FareyProfile.three_small
