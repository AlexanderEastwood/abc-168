import SupplyBounds

/-! An elementary short-interval prime bound for the Farey block construction.
    The finite iteration cuts off after four applications of ψ(y) ≤ A(y)+ψ(y/6). -/
noncomputable section
namespace FareyProfile
open Real Chebyshev Finset

namespace Supply

theorem small_log {x : ℝ} (hx : (10:ℝ)^7 ≤ x) :
    1 + log (5*x/4) ≤ √x / 150 := by
  have hp : 0 < x := by linarith
  have hs : 3000 ≤ √x := by
    nlinarith [sq_sqrt hp.le, sqrt_nonneg x]
  have hm : log 11250000 ≤ 24 * log 2 := by
    have h := log_le_log (show (0:ℝ) < 11250000 by norm_num)
      (show (11250000:ℝ) ≤ 2^24 by norm_num)
    rw [log_pow] at h
    norm_num at h
    exact h
  have ht := log_le_sub_one_of_pos (show 0 < √x/3000 by positivity)
  have e : 5*x/4 = 11250000 * (√x/3000)^2 := by
    rw [div_pow, sq_sqrt hp.le]
    ring
  rw [e, log_mul (by norm_num) (by positivity), log_pow]
  norm_num
  linarith only [hm,hs,ht,log_two_lt_d9]

theorem theta_growth {x : ℝ} (hx : (10:ℝ)^7 ≤ x) :
    θ x < θ (5*x/4) := by
  have hp : 0 < x := by linarith
  have hy : 1 ≤ 5*x/4 := by linarith
  have hs : 3000 ≤ √x := by
    nlinarith [sq_sqrt hp.le, sqrt_nonneg x]
  have hsq := sq_sqrt hp.le
  have h₁ : √(5*x/4) ≤ 3/2*√x := by
    nlinarith [sq_sqrt (show 0 ≤ 5*x/4 by linarith)]
  have h₂ := small_log hx
  have h₃ : 2 * √(5*x/4) * log (5*x/4) ≤ x/50 := by
    calc
      _ ≤ 2 * (3/2*√x) * (√x/150) := by
        have hlog := log_nonneg hy
        gcongr
        linarith
      _ = x/50 := by nlinarith only [hsq]
  have h₄ : √x ≤ x/3000 := by nlinarith only [hs,hsq]
  have h₅ := log_le_log hp (show x ≤ 5*x/4 by linarith)
  have h₆ := (A_bounds (show 30 ≤ 5*x/4 by linarith)).1.trans (A_le_psi _)
  have h₇ := (psi_sub_theta_le hy).trans h₃
  have h₈ := (theta_le_psi x).trans (psi_upper hx)
  linarith only [hp,h₂,h₄,h₅,h₆,h₇,h₈]

end Supply

theorem prime_supply {x : ℝ} (hx : (10:ℝ)^7 ≤ x) :
    ∃ p : ℕ, p.Prime ∧ x < (p:ℝ) ∧ (p:ℝ) ≤ 5*x/4 := by
  by_contra h
  have hp : 0 < x := by linarith
  have e : (Ioc 0 ⌊x⌋₊).filter Nat.Prime = (Ioc 0 ⌊5*x/4⌋₊).filter Nat.Prime := by
    ext p
    simp only [mem_filter, mem_Ioc, Nat.le_floor_iff hp.le,
      Nat.le_floor_iff (show 0 ≤ 5*x/4 by positivity)]
    constructor
    · rintro ⟨⟨a,b⟩,c⟩
      exact ⟨⟨a, by linarith⟩,c⟩
    · rintro ⟨⟨a,b⟩,c⟩
      exact ⟨⟨a, le_of_not_gt fun h' => h ⟨p,c,h',b⟩⟩,c⟩
  have g := Supply.theta_growth hx
  rw [theta, theta, e] at g
  exact lt_irrefl _ g

end FareyProfile

#print axioms FareyProfile.Supply.theta_growth
#print axioms FareyProfile.prime_supply
