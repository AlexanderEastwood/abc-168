import Bounds
/-! Convergence from a uniform positive lower bound at three steps. -/
noncomputable section
namespace FareyMoment.Walk
open Matrix Finset
variable {X : Type*} [Fintype X] [DecidableEq X] {P : Matrix X X ℝ}

private theorem sum_row_power (hr : ∀ i, ∑ j, P i j = 1) (t : ℕ) (i : X) :
    ∑ j, (P ^ t) i j = 1 := by
  induction t with
  | zero => simp [Matrix.one_apply]
  | succ t ih =>
    simp only [pow_succ,Matrix.mul_apply]
    rw [sum_comm]
    simp only [← Finset.mul_sum,hr,mul_one,ih]

private theorem strict_eigen (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1)
    {δ : ℝ} (hδ : 0 < δ) (hm : ∀ i j, δ ≤ (P ^ 3) i j)
    {v : X → ℝ} {a : ℝ} (hne : v ≠ 0)
    (hv : (P - uniform X) *ᵥ v = a • v) : |a| < 1 := by
  by_cases hz : a = 0
  · simp [hz]
  have hzero : uniform X *ᵥ v = 0 := by
    have h : uniform X *ᵥ (P-uniform X) *ᵥ v = 0 := by
      rw [mulVec_mulVec, Matrix.mul_sub, uniform_mul hp hr, uniform_idem, sub_self, zero_mulVec]
    rw [hv, mulVec_smul] at h
    exact (smul_eq_zero.mp h).resolve_left hz
  rw [sub_mulVec, hzero, sub_zero] at hv
  have hpow : (P^3) *ᵥ v = a^3 • v := by
    rw [pow_succ, sq, ← mulVec_mulVec, hv, mulVec_smul, ← mulVec_mulVec, hv,
      mulVec_smul, hv, smul_smul, smul_smul]
    ring_nf
  obtain ⟨k,hk⟩ := Function.ne_iff.mp hne
  have : Nonempty X := ⟨k⟩
  have hsum : ∑ j, v j = 0 := by
    have h := congrFun hzero k
    simp only [mulVec, dotProduct, uniform, of_apply, ← Finset.mul_sum,Pi.zero_apply] at h
    exact (mul_eq_zero.mp h).resolve_left (by positivity)
  obtain ⟨i,_,hi⟩ := univ.exists_max_image (fun j => |v j|) univ_nonempty
  have hmax : 0 < |v i| := (abs_pos.mpr hk).trans_le (hi k (mem_univ k))
  have he : a^3 * v i = ∑ j, ((P^3) i j - δ) * v j := by
    simp only [sub_mul, Finset.sum_sub_distrib, ← Finset.mul_sum, hsum, mul_zero, sub_zero]
    exact (congrFun hpow i).symm
  have hstrict : |a|^3 * |v i| < 1 * |v i| := calc
    _ = |∑ j, ((P^3) i j - δ) * v j| := by rw [← abs_pow, ← abs_mul, he]
    _ ≤ ∑ j, |((P^3) i j - δ) * v j| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ j, ((P^3) i j - δ) * |v i| := by
      refine Finset.sum_le_sum fun j hj => ?_
      rw [abs_mul,abs_of_nonneg (sub_nonneg.mpr (hm i j))]
      exact mul_le_mul_of_nonneg_left (hi j hj) (sub_nonneg.mpr (hm i j))
    _ = (1 - (Fintype.card X:ℝ)*δ) * |v i| := by
      rw [← Finset.sum_mul,Finset.sum_sub_distrib,sum_row_power hr,sum_const,card_univ,nsmul_eq_mul]
    _ < _ := (mul_lt_mul_of_pos_right (sub_lt_self _ (by positivity)) hmax)
  apply lt_of_pow_lt_pow_left₀ 3 zero_le_one
  rw [one_pow]
  exact (mul_lt_mul_iff_left₀ hmax).mp hstrict

theorem abs_lt_one (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1)
    {δ : ℝ} (hδ : 0 < δ) (hm : ∀ i j, δ ≤ (P ^ 3) i j)
    (i : X) : |(centered_hermitian hp).eigenvalues i| < 1 := by
  apply strict_eigen hp hr hδ hm _ ((centered_hermitian hp).mulVec_eigenvectorBasis i)
  intro h
  exact (centered_hermitian hp).eigenvectorBasis.orthonormal.ne_zero i
    (PiLp.ext (fun j => congrFun h j))

end FareyMoment.Walk
#print axioms FareyMoment.Walk.abs_lt_one
