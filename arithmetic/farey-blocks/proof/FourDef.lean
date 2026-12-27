import Assembly
/-! The first digit acts on the remaining three by left multiplication. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits
open scoped Fin.CommRing

def fourCount {n : ℕ} [NeZero n] (z : Primitive n) : ℕ :=
  ∑ b : Fin n, orientedCount z.val.2 (b*z.val.2-z.val.1)

def fourMass {n : ℕ} [NeZero n] (z : Primitive n) : ℝ :=
  (fourCount z:ℝ)/(n:ℝ)^4

end FareyProfile
