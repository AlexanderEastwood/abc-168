import TV

/-! # Uniform minorization and convergence of the finite walk
Subtract a constant δ from each entry of a block kernel. The remaining
kernel has nonnegative entries and common row mass 1 − |X|δ. Acting on
a centered row therefore contracts its ℓ¹ norm by at most that factor.
-/

noncomputable section
namespace FareyMoment.Walk
open Matrix Finset

variable {X : Type*} [Fintype X] [DecidableEq X] {P : Matrix X X ℝ} {δ : ℝ}

private theorem rows_pow (hr : ∀ i, ∑ j, P i j = 1) (t : ℕ) (i : X) :
    ∑ j, (P ^ t) i j = 1 := by
  induction t with
  | zero => simp [Matrix.one_apply]
  | succ t ih =>
    simp only [pow_succ,Matrix.mul_apply]
    rw [sum_comm]
    simp only [← mul_sum,hr,mul_one,ih]

private theorem nonneg_pow (hn : ∀ i j, 0 ≤ P i j) (t : ℕ) (i j : X) :
    0 ≤ (P ^ t) i j := by
  induction t generalizing j with
  | zero => simp [Matrix.one_apply]; split <;> norm_num
  | succ t ih =>
    rw [pow_succ,Matrix.mul_apply]
    exact sum_nonneg fun x _ => mul_nonneg (ih x) (hn x j)

private theorem unit_tv (hr : ∀ i, ∑ j, P i j = 1) (hn : ∀ i j, 0 ≤ P i j)
    (t : ℕ) (i : X) :
    tv (fun y => (P ^ t) i y) (fun _ => 1 / (Fintype.card X : ℝ)) ≤ 1 := by
  have : Nonempty X := ⟨i⟩
  have ne : (Fintype.card X : ℝ) ≠ 0 := by positivity
  have h (j : X) : |(P ^ t) i j - 1 / (Fintype.card X : ℝ)| ≤
      (P ^ t) i j + 1 / (Fintype.card X : ℝ) := by
    simpa only [abs_of_nonneg (nonneg_pow hn t i j),
      abs_of_nonneg (by positivity : (0 : ℝ) ≤ 1 / (Fintype.card X : ℝ))]
      using abs_sub ((P ^ t) i j) (1 / (Fintype.card X : ℝ))
  rw [tv,div_le_iff₀ (by norm_num : (0 : ℝ) < 2)]
  refine (sum_le_sum fun j _ => h j).trans ?_
  rw [sum_add_distrib,rows_pow hr]
  simp [ne]
  norm_num

private theorem residual_sum (hr : ∀ i, ∑ j, P i j = 1) (s : ℕ) (i : X) (δ : ℝ) :
    ∑ j, ((P ^ s) i j - δ) = 1 - (Fintype.card X : ℝ) * δ := by
  simp [sum_sub_distrib,rows_pow hr]

theorem minorization_tv (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1)
    {s : ℕ} (hm : ∀ i j, δ ≤ (P ^ s) i j) (t : ℕ) (i : X) :
    tv (fun y => (P ^ (t+s)) i y) (fun _ => 1 / (Fintype.card X:ℝ)) ≤
      tv (fun y => (P ^ t) i y) (fun _ => 1 / (Fintype.card X:ℝ)) *
      (1 - (Fintype.card X : ℝ) * δ) := by
  let u : ℝ := 1 / (Fintype.card X : ℝ)
  have col (j : X) : ∑ x, (P ^ s) x j = 1 := by
    simp_rw [(hp.pow s).isSymm.apply j,rows_pow hr]
  have e (j : X) : (P ^ (t+s)) i j - u =
      ∑ x, ((P ^ t) i x - u)*((P ^ s) x j - δ) := by
    have z : ∑ x, ((P ^ t) i x - u) = 0 := by
      have : Nonempty X := ⟨i⟩
      have ne : (Fintype.card X : ℝ) ≠ 0 := by positivity
      rw [residual_sum hr]
      simp [u,ne]
    rw [pow_add,Matrix.mul_apply]
    simp only [mul_sub,sum_sub_distrib,← sum_mul,z,zero_mul,sub_zero]
    simp only [sub_mul,sum_sub_distrib,← mul_sum,col,mul_one]
  have g (j : X) : |(P ^ (t+s)) i j - u| ≤
      ∑ x, |(P ^ t) i x - u| *((P ^ s) x j - δ) := by
    rw [e j]
    refine (abs_sum_le_sum_abs _ _).trans ?_
    exact sum_le_sum fun x _ => by rw [abs_mul,abs_of_nonneg (sub_nonneg.mpr (hm x j))]
  unfold tv
  rw [div_mul_eq_mul_div]
  apply div_le_div_of_nonneg_right _ (by norm_num)
  refine (sum_le_sum fun j _ => g j).trans ?_
  rw [sum_comm]
  simp only [← mul_sum,residual_sum hr,← sum_mul,u,le_refl]


theorem residual_range (hr : ∀ i, ∑ j, P i j = 1) (hδ : 0 ≤ δ)
    {s : ℕ} (hm : ∀ i j, δ ≤ (P ^ s) i j) (i : X) :
    0 ≤ 1 - (Fintype.card X : ℝ) * δ ∧ 1 - (Fintype.card X : ℝ) * δ ≤ 1 := by
  refine ⟨?_,sub_le_self _ (by positivity)⟩
  rw [← residual_sum hr s i δ]
  exact sum_nonneg fun j _ => sub_nonneg.mpr (hm i j)

theorem geometric_blocks (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1)
    (hP : ∀ i j, 0 ≤ P i j) (hδ : 0 ≤ δ) {s : ℕ}
    (hm : ∀ i j, δ ≤ (P ^ s) i j) (r k : ℕ) (i : X) :
    tv (fun y => (P ^ (r+s*k)) i y) (fun _ => 1 / (Fintype.card X:ℝ)) ≤
      (1 - (Fintype.card X : ℝ) * δ)^k := by
  induction k with
  | zero => simpa using unit_tv hr hP r i
  | succ k ih =>
    rw [Nat.mul_succ,← Nat.add_assoc,pow_succ]
    exact (minorization_tv hp hr hm _ i).trans
      (mul_le_mul_of_nonneg_right ih (residual_range hr hδ hm i).1)

theorem geometric (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1)
    (hP : ∀ i j, 0 ≤ P i j) (hδ : 0 ≤ δ)
    (hm : ∀ i j, δ ≤ (P ^ 3) i j) (k : ℕ) (i : X) :
    tv (fun y => (P ^ (3*k)) i y) (fun _ => 1 / (Fintype.card X:ℝ)) ≤
      (1 - (Fintype.card X : ℝ) * δ)^k := by
  simpa only [zero_add] using geometric_blocks hp hr hP hδ hm 0 k i

theorem geometric_all (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1)
    (hP : ∀ i j, 0 ≤ P i j) (hδ : 0 ≤ δ)
    (hm : ∀ i j, δ ≤ (P ^ 3) i j) (t : ℕ) (i : X) :
    tv (fun y => (P ^ t) i y) (fun _ => 1 / (Fintype.card X:ℝ)) ≤
      (1 - (Fintype.card X : ℝ) * δ)^(t/3) := by
  simpa only [Nat.mod_add_div] using geometric_blocks hp hr hP hδ hm (t%3) (t/3) i

open Filter Topology

theorem geometric_tendsto (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1)
    (hP : ∀ i j, 0 ≤ P i j) (hδ : 0 < δ) (hm : ∀ i j, δ ≤ (P ^ 3) i j) (i : X) :
    Tendsto (fun t : ℕ => tv (fun y => (P ^ t) i y)
      (fun _ => 1 / (Fintype.card X:ℝ))) atTop (𝓝 0) := by
  have : Nonempty X := ⟨i⟩
  have hr' := (residual_range hr hδ.le hm i).1
  have hlt : 1 - (Fintype.card X : ℝ) * δ < 1 := sub_lt_self _ (by positivity)
  have ht : Tendsto (fun t : ℕ => t / 3) atTop atTop := by
    apply tendsto_atTop.2
    intro b
    filter_upwards [eventually_ge_atTop (b*3)] with t h
    omega
  exact squeeze_zero (fun _ => tv_nonneg _ _)
    (fun t => geometric_all hp hr hP hδ.le hm t i)
    ((tendsto_pow_atTop_nhds_zero_of_lt_one hr' hlt).comp ht)

end FareyMoment.Walk
#print axioms FareyMoment.Walk.geometric
#print axioms FareyMoment.Walk.geometric_all
#print axioms FareyMoment.Walk.geometric_tendsto
