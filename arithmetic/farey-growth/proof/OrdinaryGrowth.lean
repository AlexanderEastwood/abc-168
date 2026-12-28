import ThinPrimes
import PairFamily

/-! A prime-product lower bound for the ordinary obstruction problem. -/
noncomputable section
namespace FareyProfile.Growth
open Finset

private theorem product_bound (s : Finset ℕ) (hp : ∀ p ∈ s, p.Prime) :
    1 - 2 * (∑ p ∈ s, 1/(p:ℝ)) ≤ ∏ p ∈ s, baseWeight (1/(p:ℝ)) := by
  induction s using Finset.induction_on with
  | empty => simp
  | @insert p s hps ih =>
    have h := ih (fun r hr => hp r (mem_insert_of_mem hr))
    have hp' : (2:ℝ) ≤ p := by exact_mod_cast (hp p (mem_insert_self _ _)).two_le
    have hi : 1/(p:ℝ) ≤ 1/2 := one_div_le_one_div_of_le (by norm_num) hp'
    have h0 : 0 ≤ 1/(p:ℝ) := by positivity
    have hl : 1-2*(1/(p:ℝ)) ≤ baseWeight (1/(p:ℝ)) := by
      unfold baseWeight
      nlinarith [mul_nonneg (sq_nonneg (1/(p:ℝ))) h0]
    have hu : baseWeight (1/(p:ℝ)) ≤ 1 :=
      (mul_le_of_le_one_left (by linarith : 0 ≤ 1-1/(p:ℝ))
        (sub_le_self 1 (sq_nonneg (1/(p:ℝ))))).trans (sub_le_self _ h0)
    have hs : 0 ≤ ∑ r ∈ s, 1/(r:ℝ) := sum_nonneg fun _ _ => by positivity
    rw [sum_insert hps,prod_insert hps]
    apply le_trans _ (mul_le_mul_of_nonneg_left h ((by linarith : 0 ≤ 1-2*(1/(p:ℝ))).trans hl))
    linarith only [hl,mul_le_of_le_one_left hs hu]

theorem ordinary_growth {q R : ℕ} (hq : 13000 ≤ Real.log (q:ℝ))
    (hp : ∀ p ∈ R.primeFactors, q < p) (hc : R.primeFactors.card ^ 21 ≤ q ^ 22) :
    19/24 < floorDensity R := by
  have hpr (p : ℕ) (hm : p ∈ R.primeFactors) := Nat.prime_of_mem_primeFactors hm
  have hs := sparse_power hq (fun p hm => ⟨hpr p hm,hp p hm⟩) hc
  exact lt_of_lt_of_le (by linarith only [hs]) (product_bound _ hpr)

end FareyProfile.Growth
#print axioms FareyProfile.Growth.ordinary_growth
