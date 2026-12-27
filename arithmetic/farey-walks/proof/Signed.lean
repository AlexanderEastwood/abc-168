import Spectrum

/-! The signed determinant matrix on canonical representatives. -/
noncomputable section
namespace FareyMoment
open scoped Fin.CommRing
open Matrix
variable {n : ℕ} [NeZero n]

def eps (x : Fin n) : ℝ := (if x = 1 then 1 else 0) - (if x = -1 then 1 else 0)

def signedA (n : ℕ) [NeZero n] : Matrix (Vertex n) (Vertex n) ℝ :=
  Matrix.of fun v w => eps (det v.val w.val)

theorem eps_neg (x : Fin n) : eps (-x) = -eps x := by
  simp only [eps,neg_eq_iff_eq_neg,neg_neg,neg_sub]

theorem signs_differ (hn : 2 < n) : (1:Fin n) ≠ -1 := by
  intro h
  have h2 : (2:Fin n) = 0 := by rw [← one_add_one_eq_two]; exact eq_neg_iff_add_eq_zero.mp h
  have e := congrArg Fin.val h2
  simp [Nat.mod_eq_of_lt hn] at e

theorem eps_one (hn : 2 < n) : eps (1:Fin n) = 1 := by simp [eps,signs_differ hn]

theorem det_reverse (a b : Pair n) : det b a = -det a b := by unfold det; ring

theorem det_neg_left (a b : Pair n) : det (-a) b = -det a b := by simp [det]; ring

theorem det_neg_right (a b : Pair n) : det a (-b) = -det a b := by simp [det]; ring

theorem signed_skew (n : ℕ) [NeZero n] : (signedA n)ᵀ = -signedA n := by
  ext v w
  simp only [signedA,transpose_apply,of_apply,Matrix.neg_apply,det_reverse v.val w.val,eps_neg]

theorem signed_diag (v : Vertex n) : signedA n v v = 0 := by
  have h := congrArg (fun A : Matrix (Vertex n) (Vertex n) ℝ => A v v) (signed_skew n)
  simp only [transpose_apply,Matrix.neg_apply] at h
  linarith

omit [NeZero n] in
theorem normalize_sign (v : Pair n) : rep v = v ∨ rep v = -v := by unfold rep; split <;> simp
end FareyMoment
