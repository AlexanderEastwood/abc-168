import Bounds

/-!
# Total variation on finite spaces

The product bound uses a coupling-free triangle inequality. A deterministic
map can only decrease the error. For two doubly stochastic steps, subtracting
the uniform projection gives an exact product of the two centered kernels.
-/

noncomputable section
namespace FareyMoment.Walk
open Matrix Finset
open scoped Kronecker
variable {X Y : Type*} [Fintype X] [Fintype Y]

def tv (a b : X → ℝ) := (∑ x, |a x - b x|) / 2

theorem tv_nonneg (a b : X → ℝ) : 0 ≤ tv a b :=
  div_nonneg (sum_nonneg fun _ _ => abs_nonneg _) (by norm_num)

private theorem twice_tv (a b : X → ℝ) : (∑ x, |a x - b x|) = 2 * tv a b := by
  unfold tv
  ring

variable {P Q : Matrix X X ℝ} {ε δ : ℝ}

/-- Only the row sums of P and column sums of Q enter the identity.
The inequality remains valid for signed kernels. -/
theorem tv_mul (hr : ∀ i, ∑ j, P i j = 1) (hc : ∀ j, ∑ i, Q i j = 1)
    (hP : ∀ i, tv (P i) (uniform X i) ≤ ε)
    (hQ : ∀ i, tv (Q i) (uniform X i) ≤ δ) (i : X) :
    tv ((P * Q) i) (uniform X i) ≤ 2 * ε * δ := by
  have hδ := (tv_nonneg _ _).trans (hQ i)
  have hu : uniform X * Q = uniform X := by
    ext x y
    simp only [uniform,Matrix.mul_apply,of_apply,← Finset.mul_sum,hc,mul_one]
  have e : P * Q - uniform X = (P - uniform X) * (Q - uniform X) := by
    rw [Matrix.mul_sub,Matrix.sub_mul,Matrix.sub_mul,mul_uniform hr,hu,uniform_idem,
      sub_self,sub_zero]
  have g (j : X) : |(P * Q) i j - uniform X i j| ≤
      ∑ x, |P i x - uniform X i x| * |Q x j - uniform X x j| := by
    rw [← Matrix.sub_apply,e,Matrix.mul_apply]
    simpa only [Matrix.sub_apply, abs_mul] using
      (Finset.abs_sum_le_sum_abs
        (fun x => (P-uniform X) i x * (Q-uniform X) x j) univ)
  rw [tv,div_le_iff₀ (by norm_num : (0:ℝ)<2)]
  refine le_trans (sum_le_sum (fun j _ => g j)) ?_
  rw [Finset.sum_comm]
  calc
    _ ≤ ∑ x, |P i x - uniform X i x| * (2 * δ) := by
      apply sum_le_sum
      intro x _
      rw [← Finset.mul_sum, twice_tv]
      exact mul_le_mul_of_nonneg_left
        (mul_le_mul_of_nonneg_left (hQ x) (by norm_num)) (abs_nonneg _)
    _ ≤ 2 * ε * (2 * δ) := by
      rw [← Finset.sum_mul, twice_tv]
      exact mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_left (hP i) (by norm_num)) (by positivity)
    _ = _ := by ring

theorem tv_square [DecidableEq X] (hr : ∀ i, ∑ j, P i j = 1)
    (hc : ∀ j, ∑ i, P i j = 1) (h : ∀ i, tv (P i) (uniform X i) ≤ ε) (i : X) :
    tv ((P ^ 2) i) (uniform X i) ≤ 2 * ε^2 := by
  rw [pow_two,pow_two,← mul_assoc]
  exact tv_mul hr hc h h i

def joint (a : X → ℝ) (b : Y → ℝ) (z : X × Y) : ℝ := a z.1 * b z.2

/-- The two middle factors are probability distributions. -/
theorem tv_product (a b : X → ℝ) (c d : Y → ℝ)
    (hb : ∀ x, 0 ≤ b x) (hsb : ∑ x, b x = 1)
    (hc : ∀ y, 0 ≤ c y) (hsc : ∑ y, c y = 1) :
    tv (joint a c) (joint b d) ≤ tv a b + tv c d := by
  have e (x : X) (y : Y) : |a x * c y - b x * d y| ≤
      |a x - b x| * c y + b x * |c y - d y| := by
    rw [show a x * c y - b x * d y = (a x - b x) * c y + b x * (c y - d y) by ring]
    simpa only [abs_mul,abs_of_nonneg (hb x),abs_of_nonneg (hc y)]
      using abs_add_le ((a x - b x) * c y) (b x * (c y - d y))
  unfold tv
  rw [Fintype.sum_prod_type,← add_div]
  apply div_le_div_of_nonneg_right _ (by norm_num)
  refine le_trans (sum_le_sum fun x _ => sum_le_sum fun y _ => e x y) ?_
  simp only [Finset.sum_add_distrib,← Finset.mul_sum,hsc,mul_one,← Finset.sum_mul,hsb,one_mul,le_refl]

def push [DecidableEq Y] (f : X → Y) (a : X → ℝ) (y : Y) : ℝ :=
  ∑ x, if f x = y then a x else 0

theorem tv_push [DecidableEq Y] (f : X → Y) (a b : X → ℝ) :
    tv (push f a) (push f b) ≤ tv a b := by
  have e (y : Y) : |push f a y - push f b y| ≤ ∑ x, if f x = y then |a x - b x| else 0 := by
    unfold push
    rw [← Finset.sum_sub_distrib]
    refine le_trans (Finset.abs_sum_le_sum_abs _ _) ?_
    apply sum_le_sum
    intro x _
    by_cases h : f x = y <;> simp [h]
  unfold tv
  apply div_le_div_of_nonneg_right _ (by norm_num)
  refine le_trans (sum_le_sum fun y _ => e y) ?_
  rw [Finset.sum_comm]
  simp

/-- Tensorization for two finite walks. -/
theorem tv_tensor (A : Matrix X X ℝ) (B : Matrix Y Y ℝ)
    (bnn : ∀ i j, 0 ≤ B i j) (br : ∀ i, ∑ j, B i j = 1)
    (hA : ∀ i, tv (A i) (uniform X i) ≤ ε)
    (hB : ∀ j, tv (B j) (uniform Y j) ≤ δ) (z : X × Y) :
    tv ((A ⊗ₖ B) z) (uniform (X × Y) z) ≤ ε + δ := by
  have : Nonempty X := ⟨z.1⟩
  have hn : (Fintype.card X : ℝ) ≠ 0 := by positivity
  have u : uniform (X × Y) z = joint (uniform X z.1) (uniform Y z.2) := by
    funext q
    simp [uniform,joint,Fintype.card_prod,mul_comm]
  rw [u]
  exact (tv_product (A z.1) (uniform X z.1) (B z.2) (uniform Y z.2)
    (fun _ => by simp [uniform]) (by simp [uniform,hn])
    (bnn z.2) (br z.2)).trans (add_le_add (hA _) (hB _))

/-- Iterated mixing from a bound on the first two steps. -/
theorem tv_four [DecidableEq X] (hp : P.IsHermitian) (hr : ∀ i, ∑ j, P i j = 1)
    (h : ∀ i, tv ((P ^ 2) i) (uniform X i) ≤ ε) (i : X) :
    tv ((P ^ 4) i) (uniform X i) ≤ 2 * ε^2 := by
  have r (i : X) : ∑ j, (P ^ 2) i j = 1 := by
    rw [pow_two]
    simp only [Matrix.mul_apply]
    rw [Finset.sum_comm]
    simp only [← Finset.mul_sum,hr,mul_one]
  have c (j : X) : ∑ i, (P ^ 2) i j = 1 := by
    simp_rw [(hp.pow 2).isSymm.apply j,r]
  rw [show (4:ℕ)=2*2 by rfl,pow_mul]
  exact tv_square r c h i

theorem farey_tv_four {n : ℕ} [NeZero n] (hn : 2 < n)
    (h : ∀ i, tv ((step n ^ 2) i) (uniform (Vertex n) i) ≤ ε) (i : Vertex n) :
    tv ((step n ^ 4) i) (uniform (Vertex n) i) ≤ 2 * ε^2 :=
  tv_four (step_hermitian n) (step_rows hn) h i

end FareyMoment.Walk

#print axioms FareyMoment.Walk.tv_mul
#print axioms FareyMoment.Walk.tv_square
#print axioms FareyMoment.Walk.tv_product
#print axioms FareyMoment.Walk.tv_push
#print axioms FareyMoment.Walk.tv_tensor
#print axioms FareyMoment.Walk.farey_tv_four
