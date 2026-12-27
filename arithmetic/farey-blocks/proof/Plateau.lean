import ProductTest

/-! A repeated factor has no further effect after the first equality.
An explicit bound in the opposite direction removes the need for any
assumption on the least tail prime when the lift exponent is fixed. -/
noncomputable section
namespace FareyProfile
open Finset Filter Topology

theorem floor_bounds (n : ℕ) : 0 < floorDensity n ∧ floorDensity n ≤ Real.exp (-alpha n) := by
  have h (q : ℕ) (hq : q ∈ n.primeFactors) :
      0 < baseWeight (1/(q:ℝ)) ∧ baseWeight (1/(q:ℝ)) ≤ Real.exp (-(1/(q:ℝ))) := by
    have hq' : (1:ℝ) < q := by exact_mod_cast (Nat.mem_primeFactors.mp hq).1.one_lt
    let r := 1/(q:ℝ)
    have hr : 0 < r := by unfold r; positivity
    have hr' : r < 1 := by
      unfold r
      rw [div_lt_iff₀ (by linarith : 0 < (q:ℝ)),one_mul]
      exact hq'
    have hs := sub_pos.mpr hr'
    refine ⟨mul_pos (by nlinarith : 0 < 1-r^2) hs,?_⟩
    exact (mul_le_of_le_one_left hs.le (sub_le_self 1 (sq_nonneg r))).trans
      (by linarith [Real.add_one_le_exp (-r)] : 1-r ≤ Real.exp (-r))
  refine ⟨prod_pos fun q hq => (h q hq).1,?_⟩
  rw [alpha,← sum_neg_distrib,Real.exp_sum]
  exact prod_le_prod₀ (fun q hq => (h q hq).1.le) fun q hq => (h q hq).2

theorem offset_bounds (n : ℕ) : 2 ≤ liftOffset n ∧ liftOffset n ≤ 7/2 := by
  unfold liftOffset
  split_ifs <;> norm_num

variable {p N e : ℕ} [NeZero p] [NeZero N]

theorem product_tie (hp : p.Prime) (ho : 2 < p) (he : 0 < e)
    (cop : p.Coprime N) (hN : Odd N) :
    distance (p^e*N) 3 = distance (p^(e+1)*N) 3 ↔
      2 ≤ ((e:ℝ)+liftOffset N)*floorDensity (p*N) := by
  rw [← not_lt,← product_test hp ho he cop hN]
  exact ⟨fun h => not_lt_of_ge h.ge,fun h => le_antisymm
    (power_monotone hp he ho cop) (le_of_not_gt h)⟩

theorem first_tie_permanent (hp : p.Prime) (ho : 2 < p) (he : 0 < e)
    (cop : p.Coprime N) (hN : Odd N)
    (ht : distance (p^e*N) 3 = distance (p^(e+1)*N) 3) (j : ℕ) :
    distance (p^e*N) 3 = distance (p^(e+j)*N) 3 := by
  induction j with
  | zero => rfl
  | succ j ih =>
    refine ih.trans ((product_tie hp ho (show 0 < e+j by omega) cop hN).mpr ?_)
    refine ((product_tie hp ho he cop hN).mp ht).trans ?_
    exact mul_le_mul_of_nonneg_right (add_le_add_left
      (by exact_mod_cast Nat.le_add_right e j : (e:ℝ) ≤ ↑(e+j)) _) (floor_bounds _).1.le

theorem plateau_exists (hp : p.Prime) (ho : 2 < p) (cop : p.Coprime N) (hN : Odd N) :
    ∃ k : ℕ, 0 < k ∧ ∀ j : ℕ, distance (p^k*N) 3 = distance (p^(k+j)*N) 3 := by
  obtain ⟨u,hu⟩ := exists_nat_gt (2 / floorDensity (p*N))
  refine ⟨u+1,Nat.succ_pos u,first_tie_permanent hp ho (Nat.succ_pos u) cop hN ?_⟩
  apply (product_tie hp ho (Nat.succ_pos u) cop hN).mpr
  rw [← div_le_iff₀ (floor_bounds _).1]
  push_cast
  linarith [(offset_bounds N).1]

theorem lift_large (hp : p.Prime) (ho : 2 < p) (he : 0 < e)
    (cop : p.Coprime N) (hN : Odd N)
    (ha : ((e:ℝ)+7/2)*Real.exp (-alpha N) < 2) :
    distance (p^e*N) 3 < distance (p^(e+1)*N) 3 := by
  apply (product_test hp ho he cop hN).mpr
  have hs : alpha (p*N) = 1/(p:ℝ)+alpha N := by
    simpa only [pow_one,alpha] using prime_sum hp (show 0 < 1 by decide) (NeZero.pos N)
      (cop.pow_left 1) (fun q => 1/(q:ℝ))
  have hx : Real.exp (-alpha (p*N)) ≤ Real.exp (-alpha N) := by
    rw [Real.exp_le_exp,hs]
    linarith [show 0 < 1/(p:ℝ) by positivity]
  refine lt_of_le_of_lt ?_ ha
  exact mul_le_mul (by linarith [(offset_bounds N).2]) ((floor_bounds _).2.trans hx)
    (floor_bounds _).1.le (by positivity)

end FareyProfile
#print axioms FareyProfile.floor_bounds
#print axioms FareyProfile.offset_bounds
#print axioms FareyProfile.product_tie
#print axioms FareyProfile.first_tie_permanent
#print axioms FareyProfile.plateau_exists
#print axioms FareyProfile.lift_large
