import UnitLift
import Reach
import Return
import Radius
import Contraction

/-!
For every n > 2 and any initial frame, obtain actual TV convergence, a
computable geometric bound, the spectral estimates using the maximum modulus
of the centered eigenvalues and the exact Euclidean tolerance test.
No spectral formula in terms of the prime divisors is assumed.
-/
noncomputable section
namespace FareyMoment.Walk
open Digits FareyProfile Finset Filter Topology
variable {n : ℕ} [NeZero n]

theorem three_lower (hn : 2 < n) (i j : Vertex n) :
    2 / (n:ℝ)^3 ≤ (step n ^ 3) i j :=
  three_positive_double hn (exists_digit_unit hn) i j

theorem step_nonneg (n : ℕ) [NeZero n] (i j : Vertex n) : 0 ≤ step n i j := by
  simp only [step,Matrix.smul_apply,smul_eq_mul,realA,Matrix.of_apply]
  split <;> positivity

theorem word_tv_bound (hn : 2 < n) (f : Frame n) (t : ℕ) :
    tv (wordMass f t) (fun _ => 1 / (Fintype.card (Vertex n):ℝ)) ≤
      (1 - (Fintype.card (Vertex n) : ℝ) * (2 / (n:ℝ)^3))^(t/3) := by
  rw [show wordMass f t = fun y => (step n ^ t) f.vertex y from funext (word_law hn f t)]
  exact geometric_all (step_hermitian n) (step_rows hn) (step_nonneg n)
    (by positivity) (three_lower hn) t f.vertex

theorem word_tv_tendsto (hn : 2 < n) (f : Frame n) :
    Tendsto (fun t : ℕ => tv (wordMass f t)
      (fun _ => 1 / (Fintype.card (Vertex n):ℝ))) atTop (𝓝 0) := by
  have h (t : ℕ) : wordMass f t = fun y => (step n ^ t) f.vertex y := funext (word_law hn f t)
  simp_rw [h]
  exact geometric_tendsto (step_hermitian n) (step_rows hn) (step_nonneg n)
    (by positivity) (three_lower hn) f.vertex

def rate (n : ℕ) [NeZero n] : ℝ :=
  univ.sup' ⟨base n,mem_univ _⟩ (fun i => |(centered_hermitian (step_hermitian n)).eigenvalues i|)

theorem rate_upper (i : Vertex n) :
    |(centered_hermitian (step_hermitian n)).eigenvalues i| ≤ rate n :=
  le_sup' (fun j => |(centered_hermitian (step_hermitian n)).eigenvalues j|) (mem_univ i)

theorem rate_range (hn : 2 < n) : 0 ≤ rate n ∧ rate n < 1 := by
  refine ⟨(abs_nonneg _).trans (rate_upper (base n)), ?_⟩
  apply (Finset.sup'_lt_iff _).mpr
  intro i _
  exact abs_lt_one (step_hermitian n) (step_rows hn) (δ:=2/(n:ℝ)^3)
    (by positivity) (three_lower hn) i

theorem corrected_coordinate (hn : 2 < n) (f : Frame n) (t : ℕ) (i : Vertex n) :
    |wordMass f t i - (Fintype.card (Vertex n) : ℝ)⁻¹| ≤
        (1 - (Fintype.card (Vertex n) : ℝ)⁻¹) * (rate n)^t :=
  word_bound hn rate_upper f t i

theorem corrected_euclidean (hn : 2 < n) (f : Frame n) (t : ℕ) :
    (∑ i, (wordMass f t i - (Fintype.card (Vertex n) : ℝ)⁻¹)^2) ≤
      (1 - (Fintype.card (Vertex n) : ℝ)⁻¹) * (rate n)^(2*t) :=
  word_euclidean hn rate_upper f t

theorem corrected_tolerance (hn : 2 < n) (f : Frame n) (t : ℕ) {δ : ℝ} (hd : 0 < δ) :
    Real.sqrt (∑ i, (wordMass f t i - (Fintype.card (Vertex n) : ℝ)⁻¹)^2) < δ ↔
      (Matrix.trace (step n ^ (2*t)) - 1) / Fintype.card (Vertex n) < δ^2 := by
  simp_rw [word_law hn]
  rw [farey_euclidean_exact hn]
  exact Real.sqrt_lt' hd

end FareyMoment.Walk
#print axioms FareyMoment.Walk.three_lower
#print axioms FareyMoment.Walk.word_tv_bound
#print axioms FareyMoment.Walk.word_tv_tendsto
#print axioms FareyMoment.Walk.rate_range
#print axioms FareyMoment.Walk.corrected_coordinate
#print axioms FareyMoment.Walk.corrected_euclidean
#print axioms FareyMoment.Walk.corrected_tolerance
