import LowMark
import FreshThree
import SubsetMatch
import LowChain

/-!
The least local mark is fixed at one prime. The other primes interpolate
between the ordinary and flat densities. The interval for a strict
crossing is wide enough to apply low_chain with k = 4.
-/
noncomputable section
namespace FareyProfile
open FareyMoment.Digits Finset

private theorem mark_base_lower {p : ℕ} (h5 : 5 ≤ p) : 3/4 ≤ baseWeight (1/(p:ℝ)) := by
  have hl : (5:ℝ) ≤ p := by exact_mod_cast h5
  have hr := one_div_le_one_div_of_le (by norm_num : (0:ℝ) < 5) hl
  have hh : 24/25 ≤ 1-(1/(p:ℝ))^2 := by
    nlinarith [show 0 ≤ 1/(p:ℝ) by positivity]
  exact le_trans (show (3:ℝ)/4 ≤ (24/25)*(4/5) by norm_num)
    (mul_le_mul hh (by linarith) (by norm_num) (by linarith))

private theorem mark_interpolate {m : ℕ} [NeZero m]
    (hm : Odd m) (h3 : Nat.Coprime 3 m) {B δ : ℝ} (hb : 3/4 ≤ B) (he : 0 ≤ δ)
    (hs : (8/27)*(B*floorDensity m)*(9/2+δ)<1) :
    ∃ t : ℝ, matched m t ∧
      16/27*((2+δ)*B*t)+40/27*(B*t)<2 ∧ 2<40/27*((2+δ)*B*t)+16/27*(B*t) := by
  have hq (q : ℕ) (hq : q ∈ m.primeFactors) : 5 ≤ q := by
    obtain ⟨hp,hd,_⟩ := Nat.mem_primeFactors.mp hq
    have h2 := hp.two_le
    have hne : q ≠ 3 := by
      rintro rfl
      exact Nat.prime_three.coprime_iff_not_dvd.mp h3 hd
    obtain ⟨j,hj⟩ := hm.of_dvd_nat hd
    omega
  have hf := flat_lower m hm hq
  have hbf : 21/32 ≤ B*flatDensity m := by
    rw [show (21:ℝ)/32 = 3/4*(7/8) by norm_num]
    exact mul_le_mul hb hf (by norm_num) (by linarith)
  have hd := mul_nonneg he (show 0 ≤ B*flatDensity m by linarith)
  let A := (16/27*(2+δ)+40/27)*(B*flatDensity m)
  let D := (40/27*(2+δ)+16/27)*(B*flatDensity m)
  have hu : 2 < D := by unfold D; linarith only [hbf,hd]
  have hw : 2 < (D-A)*(4:ℝ) := by unfold D A; linarith only [hbf,hd]
  have ha : A * lowProd m.primeFactors < 2 := by
    rw [floor_eq_flat_low m] at hs
    unfold A
    linarith only [hs]
  obtain ⟨S,hS,hlo,hhi⟩ := low_chain (k := 4) (by decide) m.primeFactors hq A D hu
    (by norm_num; exact hw) ha
  refine ⟨_,matched_subset m (NeZero.pos m) hm hq S hS,?_,?_⟩
  · unfold A at hlo
    linarith only [hlo]
  · unfold D at hhi
    linarith only [hhi]

theorem mark_cross {p e m : ℕ} [NeZero p] [NeZero m] (hp : p.Prime) (h5 : 5 ≤ p)
    (he : 0 < e) (hc : p.Coprime m) (hm : Odd m) (h3 : Nat.Coprime 3 (p^e*m))
    (hn : 2 < p^e*m)
    (hs : (8/27)*floorDensity (p^e*m)*(9/2+markExtra (p^e*m) p)<1) :
    distance (p^e*m) 3 < distance (3*(p^e*m)) 3 := by
  have hc3 : Nat.Coprime 3 m := Nat.prime_three.coprime_iff_not_dvd.mpr fun hd =>
    Nat.prime_three.coprime_iff_not_dvd.mp h3 (dvd_mul_of_dvd_right hd _)
  have hd : 0 ≤ markExtra (p^e*m) p := by
    have hl : (1:ℝ) < p := by exact_mod_cast hp.one_lt
    unfold markExtra
    split
    · exact le_rfl
    · exact div_nonneg zero_le_one (sub_nonneg.mpr hl.le)
  rw [floorDensity_mul hp he (NeZero.pos m) hc] at hs
  obtain ⟨t,ht,hlo,hhi⟩ := mark_interpolate hm hc3 (mark_base_lower h5) hd hs
  obtain ⟨z,hz,hz'⟩ := low_mark hp h5 he hc ht
  refine (fresh_three h3 hn).mpr ⟨z,?_⟩
  dsimp only
  rw [hz,hz']
  refine ⟨Or.inr hlo,hhi,?_⟩
  have hy : 0 ≤ baseWeight (1/(p:ℝ))*t := by
    rw [← hz']
    unfold countDensity
    positivity
  rw [mul_assoc]
  exact le_mul_of_one_le_left hy (by linarith only [hd])

end FareyProfile
#print axioms FareyProfile.mark_cross
