import CoreMin
import PowerGap

/-!
Uniform strict inequalities for the exceptional 3-power and the prime
whose exponent is raised. If the exceptional factor is present, p = 5
requires the larger step j = 5. Coprimality then removes 5 from the tail.
-/
noncomputable section
namespace FareyProfile

theorem core_bounds {k m p e : ℕ} (hp : p.Prime) (ho : 2 < p)
    (cop : p.Coprime (3^k*m)) (hm : Odd m) (hc : Nat.Coprime 3 m) (he : 0 < e) :
    let b := baseWeight (1/(p:ℝ))
    let a := b*(((e:ℝ)+1)*coreX k+coreY k)
    let w := (1-(1/(p:ℝ))^2)*coreX k
    (∀ q ∈ m.primeFactors, 5 ≤ q) ∧ 2 < (a+w)*(7/8) ∧
      ∃ j : ℕ, 1 ≤ j ∧ (∀ q ∈ m.primeFactors, j < q) ∧ 2 < w*(7/8)*j := by
  have hq (q : ℕ) (hq' : q ∈ m.primeFactors) : 5 ≤ q := by
    obtain ⟨hprime,hd,_⟩ := Nat.mem_primeFactors.mp hq'
    have h2 := hprime.two_le
    have h3 : q ≠ 3 := by
      rintro rfl
      exact Nat.prime_three.coprime_iff_not_dvd.mp hc hd
    obtain ⟨i,hi⟩ := hm.of_dvd_nat hd
    omega
  have he1 : (1:ℝ) ≤ e := by exact_mod_cast he
  obtain ⟨hr,_,hf,hb⟩ := power_bounds ho
  have hnd := hp.coprime_iff_not_dvd.mp cop
  dsimp only
  refine ⟨hq,?_⟩
  by_cases hk : k = 0
  · simp only [coreX,coreY,ite_eq_left hk,mul_one]
    refine ⟨?_,4,by decide,hq,?_⟩
    · nlinarith [mul_nonneg (sub_nonneg.mpr hb) (sub_nonneg.mpr he1)]
    · norm_num only [Nat.cast_ofNat]
      linarith
  have hp3 : p ≠ 3 := by
    rintro rfl
    exact hnd (dvd_mul_of_dvd_left (dvd_pow_self _ hk) _)
  obtain ⟨i,hi⟩ := hp.odd_of_ne_two (by omega)
  have hp5 : (5:ℝ) ≤ p := by exact_mod_cast (show 5 ≤ p by omega)
  have hr5 := one_div_le_one_div_of_le (by norm_num : (0:ℝ) < 5) hp5
  have hf5 : 24/25 ≤ 1-(1/(p:ℝ))^2 := by nlinarith
  have hb5 : 96/125 ≤ baseWeight (1/(p:ℝ)) := by
    calc
      (96:ℝ)/125 = (24/25)*(4/5) := by norm_num
      _ ≤ baseWeight (1/(p:ℝ)) :=
        mul_le_mul hf5 (by linarith) (by norm_num) (by linarith)
  simp only [coreX,coreY,ite_eq_right hk]
  constructor
  · have hy : 32/27 ≤ threeOther k := by unfold threeOther; split <;> norm_num
    have hu : 64/27 ≤ ((e:ℝ)+1)*(16/27)+threeOther k := by linarith
    have ha := mul_le_mul hb5 hu (by norm_num) (by linarith)
    linarith
  by_cases h5 : p = 5
  · refine ⟨5,by decide,?_,?_⟩
    · intro q h
      have hne : q ≠ p := by
        rintro rfl
        exact hnd (dvd_mul_of_dvd_right (Nat.mem_primeFactors.mp h).2.1 _)
      have := hq q h
      omega
    · norm_num only [Nat.cast_ofNat]
      linarith
  have hp7 : (7:ℝ) ≤ p := by exact_mod_cast (show 7 ≤ p by omega)
  have hr7 := one_div_le_one_div_of_le (by norm_num : (0:ℝ) < 7) hp7
  have hf7 : 48/49 ≤ 1-(1/(p:ℝ))^2 := by nlinarith
  refine ⟨4,by decide,hq,?_⟩
  norm_num only [Nat.cast_ofNat]
  linarith

end FareyProfile
#print axioms FareyProfile.core_bounds
