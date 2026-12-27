import Spectrum
import Digits

/-!
# Spectral mixing for symmetric finite walks

For a symmetric transition matrix P let J be the uniform projection. The
hypothesis is a bound on the real eigenvalues of P - J. Both estimates
hold from time zero, with the exact norm of a centered point mass.
-/

noncomputable section
namespace FareyMoment.Walk
open Matrix Finset Unitary

variable {X : Type*} [Fintype X]

def uniform (X : Type*) [Fintype X] : Matrix X X ℝ :=
  Matrix.of fun _ _ => (Fintype.card X : ℝ)⁻¹

theorem uniform_hermitian (X : Type*) [Fintype X] : (uniform X).IsHermitian := by
  ext i j
  simp [uniform]

variable {P : Matrix X X ℝ}

theorem centered_hermitian (hp : P.IsHermitian) : (P - uniform X).IsHermitian :=
  hp.sub (uniform_hermitian _)

theorem mul_uniform (hr : ∀ i, ∑ j, P i j = 1) : P * uniform X = uniform X := by
  ext i j
  simp only [uniform, mul_apply, of_apply, ← Finset.sum_mul,hr,one_mul]

theorem uniform_mul (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1) :
    uniform X * P = uniform X := by
  ext i j
  have h (k : X) := hp.isSymm.apply j k
  simp only [uniform, mul_apply, of_apply,h, ← Finset.mul_sum,hr,mul_one]

theorem uniform_idem (X : Type*) [Fintype X] : uniform X * uniform X = uniform X := by
  apply mul_uniform
  intro i
  have : Nonempty X := ⟨i⟩
  have hn : (Fintype.card X : ℝ) ≠ 0 := by positivity
  simp [uniform,hn]

variable [DecidableEq X]

theorem pow_uniform (hr : ∀ i, ∑ j, P i j = 1) (t : ℕ) :
    P ^ t * uniform X = uniform X := by
  induction t with
  | zero => simp
  | succ t ih => rw [pow_succ,Matrix.mul_assoc,mul_uniform hr,ih]

theorem uniform_pow (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1) (t : ℕ) :
    uniform X * P ^ t = uniform X := by
  induction t with
  | zero => simp
  | succ t ih => rw [pow_succ,← Matrix.mul_assoc,ih,uniform_mul hp hr]

private theorem centered_mul (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1) (s t : ℕ) :
    (P ^ s - uniform X) * (P ^ t - uniform X) = P ^ (s+t) - uniform X := by
  rw [Matrix.mul_sub,Matrix.sub_mul,Matrix.sub_mul,pow_uniform hr,uniform_pow hp hr,
    uniform_idem,sub_self,sub_zero,pow_add]

/-- The return probability after twice as many steps gives the exact
squared Euclidean error of the distribution starting at a vertex. -/
theorem return_identity (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1) (t : ℕ) (i : X) :
    (∑ j, ((P ^ t) i j - (Fintype.card X : ℝ)⁻¹)^2) =
      (P ^ (2*t)) i i - (Fintype.card X : ℝ)⁻¹ := by
  have h := congrFun (congrFun (centered_mul hp hr t t) i) i
  rw [two_mul]
  have hs (j : X) := (hp.pow t).isSymm.apply i j
  simpa only [Matrix.mul_apply,Matrix.sub_apply,uniform,of_apply,hs,pow_two] using h

private theorem centered_power (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1)
    (t : ℕ) :
    (1 - uniform X) * (P - uniform X) ^ t * (1 - uniform X) = P ^ t - uniform X := by
  have e : (1 - uniform X) * (P - uniform X) ^ t = P ^ t - uniform X := by
    induction t with
    | zero => simp
    | succ t ih =>
      rw [pow_succ,← Matrix.mul_assoc,ih]
      simpa only [pow_one] using centered_mul hp hr t 1
  rw [e]
  simpa only [pow_zero,add_zero] using centered_mul hp hr t 0

/-- Spectral expansion with centered rows of the orthogonal eigenbasis. -/
private theorem weights (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1) :
    ∃ W : Matrix X X ℝ, ∀ (t : ℕ) (i j : X),
      (P ^ t) i j - (Fintype.card X : ℝ)⁻¹ =
        ∑ k, W i k * ((centered_hermitian hp).eigenvalues k)^t * W j k := by
  let U : Matrix X X ℝ := (centered_hermitian hp).eigenvectorUnitary
  let D := (1 : Matrix X X ℝ) - uniform X
  have hd : Dᵀ = D := (Matrix.isHermitian_one.sub (uniform_hermitian X)).isSymm
  refine ⟨D * U, fun t i j => ?_⟩
  have e : (P-uniform X)^t = U * Matrix.diagonal ((centered_hermitian hp).eigenvalues ^ t) *
      Uᵀ := by
    conv_lhs => rw [(centered_hermitian hp).spectral_theorem, ← map_pow, conjStarAlgAut_apply,
      Matrix.diagonal_pow,Matrix.star_eq_conjTranspose,
      Matrix.conjTranspose_eq_transpose_of_trivial]
    rfl
  have f : D * (P-uniform X)^t * D =
      (D * U) * Matrix.diagonal ((centered_hermitian hp).eigenvalues ^ t) * (D * U)ᵀ := by
    rw [e,Matrix.transpose_mul,hd]
    simp only [Matrix.mul_assoc]
  rw [show D = 1 - uniform X from rfl,centered_power hp hr] at f
  have h := congrFun (congrFun f i) j
  rw [Matrix.sub_apply,Matrix.mul_apply] at h
  simpa only [Matrix.mul_diagonal,Matrix.transpose_apply,Pi.pow_apply,D,uniform,of_apply] using h

private theorem weight_bound {a b v C : ℝ} (hc : |v| ≤ C) (t : ℕ) :
    |a * v^t * b| ≤ (a^2 + b^2) / 2 * C^t := by
  have h : |a| * |b| ≤ (a^2 + b^2) / 2 := by
    nlinarith only [sq_nonneg (|a| - |b|),sq_abs a,sq_abs b]
  rw [abs_mul,abs_mul,abs_pow,mul_right_comm]
  exact mul_le_mul h (pow_le_pow_left₀ (abs_nonneg _) hc t) (by positivity) (by positivity)

/-- Absolute error at each individual vertex of the walk. -/
theorem coordinate (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1)
    {C : ℝ} (hc : ∀ k, |(centered_hermitian hp).eigenvalues k| ≤ C) (t : ℕ) (i j : X) :
    |(P ^ t) i j - (Fintype.card X : ℝ)⁻¹| ≤ (1 - (Fintype.card X : ℝ)⁻¹) * C^t := by
  obtain ⟨W,hw⟩ := weights hp hr
  have hw0 (v : X) : ∑ k, W v k ^ 2 = 1 - (Fintype.card X : ℝ)⁻¹ := by
    simpa only [pow_zero, Matrix.one_apply_eq, mul_one,pow_two] using (hw 0 v v).symm
  rw [hw]
  refine le_trans (Finset.abs_sum_le_sum_abs _ _) ?_
  calc
    _ ≤ ∑ k, (W i k ^ 2 + W j k ^ 2) / 2 * C^t :=
      sum_le_sum fun k _ => weight_bound (hc k) t
    _ = _ := by rw [← Finset.sum_mul,← Finset.sum_div,Finset.sum_add_distrib,hw0,hw0]; ring

theorem euclidean (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1)
    {C : ℝ} (hc : ∀ k, |(centered_hermitian hp).eigenvalues k| ≤ C) (t : ℕ) (i : X) :
    (∑ j, ((P ^ t) i j - (Fintype.card X : ℝ)⁻¹)^2) ≤
      (1 - (Fintype.card X : ℝ)⁻¹) * C^(2*t) := by
  rw [return_identity hp hr t i]
  exact (le_abs_self _).trans (coordinate hp hr hc (2*t) i i)

section Farey

variable {n : ℕ} [NeZero n]

/-- Transition matrix of the uniform-digit walk. -/
def step (n : ℕ) [NeZero n] : Matrix (Vertex n) (Vertex n) ℝ := (n:ℝ)⁻¹ • realA n

theorem step_hermitian (n : ℕ) [NeZero n] : (step n).IsHermitian :=
  (realA_hermitian n).smul (by simp [IsSelfAdjoint])

theorem step_rows (hn : 2 < n) (i : Vertex n) : ∑ j, step n i j = 1 := by
  obtain ⟨f,hf⟩ := Digits.exists_frame i
  have e : ∑ j, A n i j = n := by
    simpa [hf] using (Digits.sum_digits hn f (fun _ => 1)).symm
  have er : ∑ j, realA n i j = (n:ℝ) := by
    simpa [realA,A] using congrArg (fun x : ℕ => (x:ℝ)) e
  simp only [step,Matrix.smul_apply,smul_eq_mul,← Finset.mul_sum,er]
  exact inv_mul_cancel₀ (by exact_mod_cast NeZero.ne n)

/-- Probability at an endpoint of a uniformly sampled word of t digits.
The arithmetic estimate on the centered spectrum is an explicit premise. -/
theorem word_bound (hn : 2 < n) {C : ℝ}
    (hc : ∀ k, |(centered_hermitian (step_hermitian n)).eigenvalues k| ≤ C)
    (f : Digits.Frame n) (t : ℕ) (i : Vertex n) :
    |((Finset.univ.filter (fun w : Fin t → Fin n => Digits.endpoint f w = i)).card : ℝ) /
      (Fintype.card (Fin t → Fin n) : ℝ) - (Fintype.card (Vertex n) : ℝ)⁻¹| ≤
        (1 - (Fintype.card (Vertex n) : ℝ)⁻¹) * C^t := by
  rw [Digits.probability_eq_walk hn]
  exact coordinate (step_hermitian n) (step_rows hn) hc t f.vertex i

theorem word_euclidean (hn : 2 < n) {C : ℝ}
    (hc : ∀ k, |(centered_hermitian (step_hermitian n)).eigenvalues k| ≤ C)
    (f : Digits.Frame n) (t : ℕ) :
    (∑ i : Vertex n, (((Finset.univ.filter (fun w : Fin t → Fin n =>
        Digits.endpoint f w = i)).card : ℝ) / (Fintype.card (Fin t → Fin n) : ℝ)
      - (Fintype.card (Vertex n) : ℝ)⁻¹)^2) ≤
      (1 - (Fintype.card (Vertex n) : ℝ)⁻¹) * C^(2*t) := by
  simp_rw [Digits.probability_eq_walk hn]
  exact euclidean (step_hermitian n) (step_rows hn) hc t f.vertex

private theorem diagonal_constant (t : ℕ) (i : Vertex n) :
    (step n ^ t) i i = (step n ^ t) (base n) (base n) := by
  obtain ⟨e,he,h⟩ := transitive i
  have preserve (p : ℕ) (u v : Vertex n) : (step n ^ p) (e u) (e v) = (step n ^ p) u v := by
    induction p generalizing u v with
    | zero => simp [Matrix.one_apply]
    | succ p ih =>
      rw [pow_succ,Matrix.mul_apply,Matrix.mul_apply,← Equiv.sum_comp e]
      simp only [ih]
      simp only [step,Matrix.smul_apply,realA,Matrix.of_apply,h]
  rw [← he, preserve]

/-- Transitivity yields an exact formula for every starting vertex. -/
theorem farey_return (t : ℕ) (i : Vertex n) :
    (step n ^ t) i i = Matrix.trace (step n ^ t) / Fintype.card (Vertex n) := by
  have : Nonempty (Vertex n) := ⟨i⟩
  have hc : (Fintype.card (Vertex n) : ℝ) ≠ 0 := by positivity
  rw [eq_div_iff hc,Matrix.trace]
  simp only [Matrix.diag_apply,diagonal_constant,sum_const,card_univ,nsmul_eq_mul,mul_comm]

theorem farey_euclidean_exact (hn : 2 < n) (t : ℕ) (i : Vertex n) :
    (∑ j, ((step n ^ t) i j - (Fintype.card (Vertex n) : ℝ)⁻¹)^2) =
      (Matrix.trace (step n ^ (2*t)) - 1) / Fintype.card (Vertex n) := by
  rw [return_identity (step_hermitian n) (step_rows hn),farey_return,sub_div,one_div]

end Farey

end FareyMoment.Walk

#print axioms FareyMoment.Walk.coordinate
#print axioms FareyMoment.Walk.euclidean
#print axioms FareyMoment.Walk.return_identity
#print axioms FareyMoment.Walk.word_bound
#print axioms FareyMoment.Walk.word_euclidean
#print axioms FareyMoment.Walk.farey_euclidean_exact
