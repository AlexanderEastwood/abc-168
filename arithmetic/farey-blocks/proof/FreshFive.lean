import FlatMatch
import FreshPrime

/-! A column of equal flat density at the old odd modulus can be extended
on both sides of the clipping threshold for every fresh prime at least 5.
At 5 the old modulus excludes 5, improving the required product bound. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits Finset
open scoped Fin.CommRing

private theorem flat_upper (n : ℕ) : flatDensity n ≤ 1 := by
  apply prod_le_one₀ _ (fun p _ => sub_le_self 1 (sq_nonneg _))
  intro p h
  have hp : (1:ℝ) ≤ p := by exact_mod_cast (Nat.prime_of_mem_primeFactors h).pos
  have hr := one_div_le_one_div_of_le (by norm_num : (0:ℝ) < 1) hp
  nlinarith [show 0 ≤ 1/(p:ℝ) by positivity]

theorem marked_prime_pair {p : ℕ} [NeZero p] (hp : p.Prime) (ho : 2 < p) :
    ∃ v : Primitive p, countDensity v = baseWeight (1/(p:ℝ)) ∧
      countDensity (primitiveNeg v) = baseWeight (1/(p:ℝ)) + (1-(1/(p:ℝ))^2) := by
  let v : Primitive p := ⟨(1,1),(0,1),by simp [det]⟩
  have h1 : v.val.2.val = 1 := (Fin.val_one' p).trans (Nat.mod_eq_of_lt hp.one_lt)
  have hv : v.val.2 ≠ 0 := by
    intro e
    rw [e,Fin.val_zero] at h1
    omega
  have h2 : (primitiveNeg v).val.2.val = p-1 := by
    change (-v.val.2).val = _
    rw [Fin.val_neg,ite_eq_right hv,h1]
  have eq' (n : ℕ) [NeZero n] (e : p^1 = n) (x : Primitive n) :
      countDensity x = if p ∣ x.val.2.val then 1-(1/(p:ℝ))^2
      else layer p (x.val.2.val+1) 1 (baseWeight (1/(p:ℝ))) (1-(1/(p:ℝ))^2) := by
    subst n
    exact layer_density hp (by decide) x
  have eq := eq' p (pow_one p)
  refine ⟨v,?_,?_⟩
  · rw [eq,h1,ite_eq_right hp.not_dvd_one]
    exact layer_ordinary (by decide) (fun h => ho.not_ge (Nat.le_of_dvd (by decide) h)) _ _
  · have hd : ¬ p ∣ p-1 := fun h =>
      (by omega : p-1 < p).not_ge (Nat.le_of_dvd (by omega) h)
    rw [eq,h2,ite_eq_right hd,show p-1+1 = p by omega]
    simp [layer]

private theorem marked_above {r C r₀ C₀ : ℝ}
    (hr : 0 ≤ r) (hu : r ≤ r₀) (hv : r₀ ≤ 1) (hc : C₀ ≤ C) (hc' : 0 ≤ C₀)
    (h : 2 < (1-r₀^2)*(3-2*r₀)*C₀) :
    2 < baseWeight r*C + (baseWeight r + (1-r^2))*C := by
  have hh : 0 ≤ 1-r^2 := by nlinarith
  rw [show baseWeight r*C + (baseWeight r + (1-r^2))*C =
      (1-r^2)*(3-2*r)*C by unfold baseWeight; ring]
  refine h.trans_le (mul_le_mul ?_ hc hc' (mul_nonneg hh (by linarith)))
  exact mul_le_mul (by nlinarith) (by linarith) (by linarith) hh

theorem fresh_five {p N : ℕ} [NeZero p] [NeZero N] (hp : p.Prime) (ho : 5 ≤ p)
    (cop : p.Coprime N) (hn : 2 < N) (hN : Odd N) :
    distance N 3 < distance (p*N) 3 := by
  have ho' : 2 < p := by omega
  obtain ⟨z,hz,hz'⟩ := matched_flat_all N (NeZero.pos N) hN
  have hm : matched p (1-(1/(p:ℝ))^2) := by
    simpa only [pow_one] using matched_flat hp (show 0 < 1 by decide)
  obtain ⟨u,hu,hu'⟩ := hm
  obtain ⟨v,hv,hv'⟩ := marked_prime_pair hp ho'
  apply (fresh_iff hp ho' cop hn).mpr
  refine ⟨z,u,v,?_,?_⟩
  · rw [hu,hu',hz,hz']
    have hC : 0 < flatDensity N := lt_of_lt_of_le (by norm_num) (flat_seven N hN)
    have hlow := mul_lt_mul_of_pos_right (show 1-(1/(p:ℝ))^2 < 1 from
      sub_lt_self _ (by positivity)) hC
    linarith only [hlow,flat_upper N]
  · rw [hv,hv',hz,hz']
    by_cases h5 : p = 5
    · subst p
      exact marked_above (by positivity) le_rfl (by norm_num)
        (flat_no_five N hN (hp.coprime_iff_not_dvd.mp cop)) (by norm_num) (by norm_num)
    have h6 : (6:ℝ) ≤ p := by exact_mod_cast (by omega : 6 ≤ p)
    exact marked_above (by positivity) (one_div_le_one_div_of_le (by norm_num) h6)
      (by norm_num) (flat_seven N hN) (by norm_num) (by norm_num)

end FareyProfile
#print axioms FareyProfile.marked_prime_pair
#print axioms FareyProfile.fresh_five
