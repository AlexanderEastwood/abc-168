import SupplyKernel

/-! Explicit bounds for the five-factorial combination, only at x ≥ 30. -/
noncomputable section
namespace FareyProfile.Supply
open Real Chebyshev

def C : ℝ := log 2 / 2 + log 3 / 3 + log 5 / 5 - log 30 / 30

theorem C_bounds : 92/100 ≤ C ∧ C ≤ 922/1000 := by
  have h30 : log 30 = log 2 + log 3 + log 5 := by
    rw [show (30 : ℝ) = 2 * 3 * 5 by norm_num,
        log_mul (by norm_num) (by norm_num), log_mul (by norm_num) (by norm_num)]
  unfold C
  constructor <;> linarith only [h30, log_two_gt_d9, log_two_lt_d9, log_three_gt_d9,
    log_three_lt_d9, log_five_gt_d9, log_five_lt_d9]

theorem L_bounds {x t : ℝ} (ht : 1 ≤ t) (htx : t ≤ x) :
    t * log t - t - (1 + log x) ≤ L t ∧ L t ≤ t * log t - t + (1 + log x) := by
  have h := log_le_log (by linarith : 0 < t) htx
  unfold L
  constructor <;> linarith only [h, le_sum_log ht, sum_log_le ht]

theorem A_bounds {x : ℝ} (hx : 30 ≤ x) :
    92/100*x - 5*(1+log x) ≤ A x ∧ A x ≤ 922/1000*x + 5*(1+log x) := by
  have pos : 0 < x := by linarith
  have h₁ := L_bounds (show 1 ≤ x by linarith) le_rfl
  have h₂ := L_bounds (show 1 ≤ x/2 by linarith) (show x/2 ≤ x by linarith)
  have h₃ := L_bounds (show 1 ≤ x/3 by linarith) (show x/3 ≤ x by linarith)
  have h₅ := L_bounds (show 1 ≤ x/5 by linarith) (show x/5 ≤ x by linarith)
  have h₃₀ := L_bounds (show 1 ≤ x/30 by linarith) (show x/30 ≤ x by linarith)
  rw [log_div pos.ne' (by norm_num)] at h₂ h₃ h₅ h₃₀
  have cl := mul_le_mul_of_nonneg_right C_bounds.1 pos.le
  have cu := mul_le_mul_of_nonneg_right C_bounds.2 pos.le
  unfold C at cl cu
  unfold A
  constructor <;> linarith only [h₁, h₂, h₃, h₅, h₃₀, cl, cu]

theorem psi_step {x : ℝ} (hx : 30 ≤ x) :
    ψ x ≤ 922/1000*x + 5*(1+log x) + ψ (x/6) :=
  (psi_le_A_add x).trans (add_le_add_left (A_bounds hx).2 _)

theorem psi_upper {x : ℝ} (hx : (10:ℝ)^7 ≤ x) :
    ψ x ≤ 1111/1000*x + 20*(1+log x) := by
  have h₁ := psi_step (show 30 ≤ x by linarith)
  have h₂ := psi_step (show 30 ≤ x/6 by linarith)
  have h₃ := psi_step (show 30 ≤ x/6/6 by linarith)
  have h₄ := psi_step (show 30 ≤ x/6/6/6 by linarith)
  have h₅ := psi_le_const_mul_self (show 0 ≤ x/6/6/6/6 by linarith)
  have h₆ : log 4 + 4 ≤ 6 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, log_pow]
    norm_num
    linarith only [log_two_lt_d9]
  have h₇ := mul_le_mul_of_nonneg_right h₆ (show 0 ≤ x/6/6/6/6 by linarith)
  have l₂ := log_le_log (show 0 < x/6 by linarith) (show x/6 ≤ x by linarith)
  have l₃ := log_le_log (show 0 < x/6/6 by linarith) (show x/6/6 ≤ x by linarith)
  have l₄ := log_le_log (show 0 < x/6/6/6 by linarith) (show x/6/6/6 ≤ x by linarith)
  linarith only [h₁,h₂,h₃,h₄,h₅,h₇,l₂,l₃,l₄,hx]

end FareyProfile.Supply

#print axioms FareyProfile.Supply.A_bounds
#print axioms FareyProfile.Supply.psi_upper
