import LiftSix
import SparseTransfer
import WindowKernel

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

def innerTent (p z x y : ℝ) := wideTent p z x (5/2*y)

theorem tent_low {p z x y : ℝ} (hp : 2 < p) (hz : z ≤ 7*x+y) :
    wideTent p z x y = 0 := by
  have hr : 1/p < 1 := (div_lt_one (by linarith : 0 < p)).mpr (by linarith)
  exact max_eq_left ((min_le_left _ _).trans
    (mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hr.le) (by linarith)))

theorem inner_no_marks {p z : ℝ} (hp : 2 < p) (hz : z ≤ 12) : noMarks (innerTent p z) := by
  intro x y h
  apply tent_low hp
  rcases h with h | h <;> linarith [h.1,h.2]

theorem inner_diag (p z t : ℝ) : innerTent p z t t = swapTent p z t := by
  unfold innerTent wideTent swapTent
  rw [show z-7*t-5/2*t=z-19/2*t by ring,
      show (7+p/(p-1))*t+5/2*t=(19/2+p/(p-1))*t by ring]

theorem sign_at_three {n : ℕ} [NeZero n] {p z : ℝ} (ho : Odd n) (hc : Nat.Coprime 3 n)
    (hp : 2 < p) (hz : z ≤ 12) :
    signAvg (3*n) (wideTent p z) = 3/8 * signAvg n (innerTent p z) := by
  rw [sign_three hc,sign_smul]
  apply sign_congr ho
  intro x y hx hy
  have h := sparse_three (fun a b => wideTent p z (a*x) (b*y))

  rw [h,one_mul,one_mul,
    tent_low hp (show z ≤ 7*(5/2*x)+y by linarith),
    tent_low hp (show z ≤ 7*(3/2*x)+(3/2*y) by linarith),add_zero,mul_zero,add_zero]
  rfl

end FareyProfile
#print axioms FareyProfile.tent_low
#print axioms FareyProfile.inner_no_marks
#print axioms FareyProfile.inner_diag
#print axioms FareyProfile.sign_at_three

