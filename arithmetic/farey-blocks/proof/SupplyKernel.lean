import Mathlib.NumberTheory.Chebyshev
import Mathlib.Analysis.SpecialFunctions.Log.Sum
import Mathlib.NumberTheory.ArithmeticFunction.Misc
import Mathlib.Analysis.Complex.ExponentialBounds

/-! The Chebyshev combination of five log-factorials lies between
    ψ(x) − ψ(x/6) and ψ(x). This uses a pointwise integer inequality. -/
noncomputable section
namespace FareyProfile.Supply
open Finset Real Chebyshev
open ArithmeticFunction hiding log id

def L (x : ℝ) := ∑ n ∈ Ioc 0 ⌊x⌋₊, log n
def A (x : ℝ) := L x - L (x/2) - L (x/3) - L (x/5) + L (x/30)

theorem log_expand {x : ℝ} {N : ℕ} (hx : ⌊x⌋₊ ≤ N) :
    L x = ∑ d ∈ Ioc 0 N, Λ d * ↑(⌊x⌋₊ / d) := by
  have h := sum_Ioc_mul_zeta_eq_sum vonMangoldt ⌊x⌋₊
  rw [vonMangoldt_mul_zeta] at h
  refine h.trans (sum_subset (Ioc_subset_Ioc le_rfl hx) ?_)
  intro d _ hd
  simp only [mem_Ioc] at hd
  by_cases t : d = 0
  · simp [t]
  rw [Nat.div_eq_of_lt (by omega)]
  simp

def step (m : ℕ) : ℝ :=
  (m : ℝ) + ↑(m/30) - (↑(m/2) + ↑(m/3) + ↑(m/5))

theorem step_bounds (m : ℕ) : 0 ≤ step m ∧ step m ≤ 1 := by
  have lo : m/2 + m/3 + m/5 ≤ m + m/30 := by omega
  have hi : m + m/30 ≤ 1 + (m/2 + m/3 + m/5) := by omega
  unfold step
  constructor
  · apply sub_nonneg.mpr
    exact_mod_cast lo
  · apply sub_le_iff_le_add.mpr
    exact_mod_cast hi

theorem step_one {m : ℕ} (h : 0 < m) (h' : m < 6) : step m = 1 := by
  have e : m + m/30 = 1 + (m/2 + m/3 + m/5) := by omega
  unfold step
  apply sub_eq_iff_eq_add.mpr
  exact_mod_cast e

theorem weight_sum (x : ℝ) :
    A x = ∑ d ∈ Ioc 0 ⌊x⌋₊, Λ d * step (⌊x⌋₊ / d) := by
  have H (k : ℕ) : ⌊x / (k : ℝ)⌋₊ ≤ ⌊x⌋₊ := by
    rw [Nat.floor_div_natCast]
    exact Nat.div_le_self _ _
  rw [A, log_expand le_rfl, log_expand (by simpa using H 2),
    log_expand (by simpa using H 3), log_expand (by simpa using H 5),
    log_expand (by simpa using H 30)]
  simp only [Nat.floor_div_ofNat, ← sum_sub_distrib, ← sum_add_distrib]
  refine sum_congr rfl fun d _ => ?_
  simp only [step, Nat.div_div_eq_div_mul, Nat.mul_comm d]
  ring

theorem A_le_psi (x : ℝ) : A x ≤ ψ x := by
  rw [weight_sum, psi]
  exact sum_le_sum fun d _ => mul_le_of_le_one_right vonMangoldt_nonneg (step_bounds _).2

theorem psi_le_A_add (x : ℝ) : ψ x ≤ A x + ψ (x/6) := by
  have sub : Ioc 0 ⌊x/6⌋₊ ⊆ Ioc 0 ⌊x⌋₊ := by
    rw [Nat.floor_div_ofNat]
    exact Ioc_subset_Ioc le_rfl (Nat.div_le_self _ _)
  rw [weight_sum, psi, psi, ← sum_sdiff sub]
  apply add_le_add_left
  trans ∑ d ∈ Ioc 0 ⌊x⌋₊ \ Ioc 0 ⌊x/6⌋₊, Λ d * step (⌊x⌋₊ / d)
  rotate_left
  · exact sum_le_sum_of_subset_of_nonneg sdiff_subset fun d _ _ =>
      mul_nonneg vonMangoldt_nonneg (step_bounds _).1
  apply sum_le_sum
  intro d hd
  simp only [mem_sdiff, mem_Ioc, Nat.floor_div_ofNat] at hd
  have hpos := Nat.div_pos hd.1.2 hd.1.1
  have hlt : ⌊x⌋₊ / d < 6 := by
    rw [Nat.div_lt_iff_lt_mul hd.1.1]
    omega
  rw [step_one hpos hlt, mul_one]

end FareyProfile.Supply

#print axioms FareyProfile.Supply.A_le_psi
#print axioms FareyProfile.Supply.psi_le_A_add
