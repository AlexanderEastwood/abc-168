import Counts
import Bounds

/-!
Three-digit reachability from a unit completion of primitive columns.
Both orientations have a word. Consequently an individual vertex
receives at least two words, from any starting vertex by transitivity.
-/

namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk
open scoped Fin.CommRing

variable {n : ℕ} [NeZero n]

theorem oriented_reach
    (hu : ∀ x : Primitive n, ∃ a : Fin n, IsUnit (a * x.val.2 - x.val.1))
    (x : Primitive n) : 1 ≤ orientedCount x.val.1 x.val.2 := by
  obtain ⟨a,hc⟩ := hu x
  change 0 < Fintype.card (OrientedWords x.val.1 x.val.2)
  apply Fintype.card_pos_iff.mpr
  refine ⟨⟨![a, (x.val.2+1)*↑hc.unit⁻¹, a*x.val.2-x.val.1], ?_⟩⟩
  rw [three_iff]
  refine ⟨Units.inv_mul_cancel_right (x.val.2+1) hc.unit, ?_⟩
  change a*x.val.2 = x.val.1 + (a*x.val.2-x.val.1)
  ring

private theorem base_reach (hn : 2 < n)
    (hu : ∀ x : Primitive n, ∃ a : Fin n, IsUnit (a * x.val.2 - x.val.1))
    (j : Vertex n) : 2 / (n:ℝ)^3 ≤ (step n ^ 3) (base n) j := by
  have hj := ((canon_iff _).mp j.property).1
  have hcount : 2 ≤ (A n ^ 3) (base n) j := by
    rw [three_kernel hn]
    exact Nat.add_le_add (oriented_reach hu ⟨j.val,hj⟩)
      (oriented_reach hu ⟨-j.val,unimod_neg hj⟩)
  rw [step, smul_pow, Matrix.smul_apply, smul_eq_mul, real_power, inv_pow,
    mul_comm, ← div_eq_mul_inv]
  exact div_le_div_of_nonneg_right (by exact_mod_cast hcount) (by positivity)

/-- Each endpoint has two distinct lifts, and both lifts occur. -/
theorem three_positive_double (hn : 2 < n)
    (hu : ∀ x : Primitive n, ∃ a : Fin n, IsUnit (a * x.val.2 - x.val.1))
    (i j : Vertex n) : 2 / (n:ℝ)^3 ≤ (step n ^ 3) i j := by
  obtain ⟨e,he,h⟩ := transitive i
  have preserve (t : ℕ) (u v : Vertex n) :
      (step n ^ t) (e u) (e v) = (step n ^ t) u v := by
    induction t generalizing u v with
    | zero => simp [Matrix.one_apply]
    | succ t ih =>
      rw [pow_succ, Matrix.mul_apply, Matrix.mul_apply, ← Equiv.sum_comp e]
      simp only [ih]
      simp only [step, Matrix.smul_apply, realA, Matrix.of_apply, h]
  have hbase := base_reach hn hu (e.symm j)
  rwa [← preserve, he, Equiv.apply_symm_apply] at hbase

theorem three_positive (hn : 2 < n)
    (hu : ∀ x : Primitive n, ∃ a : Fin n, IsUnit (a * x.val.2 - x.val.1))
    (i j : Vertex n) : 1 / (n:ℝ)^3 ≤ (step n ^ 3) i j :=
  le_trans (div_le_div_of_nonneg_right (by norm_num) (by positivity))
    (three_positive_double hn hu i j)

end FareyProfile

#print axioms FareyProfile.three_positive_double
#print axioms FareyProfile.three_positive
