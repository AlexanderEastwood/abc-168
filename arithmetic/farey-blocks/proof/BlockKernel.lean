import SparseOrder
import SweepDifference

/-!
A fixed coprime block acts by averaging the original kernel over its
normalized pair of densities. Bounding each summand directly preserves
both bounds even for odd blocks with small prime divisors.
-/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

def blockKernel (R : ℕ) [NeZero R] (z x y : ℝ) :=
  signAvg R (fun a b => swapKernel z (a*x) (b*y))

theorem block_floor {R S : ℕ} [NeZero R] [NeZero S] (hc : R.Coprime S) :
    floorDensity (R*S) = floorDensity R * floorDensity S := by
  have hd := (Nat.disjoint_primeFactors (NeZero.ne R) (NeZero.ne S)).mpr hc
  rw [floorDensity,Nat.primeFactors_mul (NeZero.ne R) (NeZero.ne S),prod_union hd]
  rfl

theorem block_crt {R S : ℕ} [NeZero R] [NeZero S] (hc : R.Coprime S) (z : ℝ) :
    signAvg (R*S) (swapKernel z) = signAvg S (blockKernel R z) := by
  unfold blockKernel signAvg
  rw [block_floor hc,pairAvg_crt hc]
  simp only [div_mul_div_comm]

private theorem norm_min {R : ℕ} [NeZero R] (ho : Odd R) (u : Primitive R) :
    1 ≤ countDensity u / floorDensity R :=
  (one_le_div (floor_bounds R).1).mpr (density_floor R (NeZero.pos R) ho u)

theorem block_no_marks {R : ℕ} [NeZero R] (ho : Odd R) {z : ℝ} (hz : z ≤ 12) :
    noMarks (blockKernel R z) := by
  intro x y h
  unfold blockKernel signAvg pairAvg
  apply sum_eq_zero
  intro u _
  exact mul_eq_zero_of_right _
    ((kernel_zero hz).scale (norm_min ho u) (norm_min ho (primitiveNeg u)) x y h)

private theorem kernel_bound {z x y : ℝ} (hz : z ≤ 12) (hx : 1 ≤ x) (hy : 1 ≤ y) :
    -1 ≤ swapKernel z x y ∧ swapKernel z x y ≤ 1 := by
  have tent (p a b : ℝ) (hp : 1 < p) (ha : 1 ≤ a) (hb : 1 ≤ b) :
      0 ≤ innerTent p z a b ∧ innerTent p z a b ≤ 12 := by
    refine ⟨le_max_left _ _,max_le (by norm_num) (min_le_of_left_le ?_)⟩
    have hp' : 0 < p := by linarith
    have h : 1/p < 1 := (div_lt_one hp').mpr (by linarith)
    exact (mul_le_mul_of_nonneg_left (by linarith : z-7*a-5/2*b ≤ 12)
      (sub_nonneg.mpr h.le)).trans (by linarith [one_div_pos.mpr hp'])
  have h11 := (sparse_weights (by decide : 5 ≤ 11)).2.2
  have h7 := (sparse_weights (by decide : 5 ≤ 7)).2.2
  have hu := tent 7 x y (by norm_num) hx hy
  have hv := tent 7 (flatRatio 11*x) (flatRatio 11*y) (by norm_num)
    (one_le_mul_of_one_le_of_one_le h11 hx) (one_le_mul_of_one_le_of_one_le h11 hy)
  have hw := tent 11 x y (by norm_num) hx hy
  have hx' := tent 11 (flatRatio 7*x) (flatRatio 7*y) (by norm_num)
    (one_le_mul_of_one_le_of_one_le h7 hx) (one_le_mul_of_one_le_of_one_le h7 hy)
  unfold swapKernel wideArm
  norm_num [unitMass,flatMass,flatRatio] at hv hx' ⊢
  constructor <;> linarith only [hu.1,hu.2,hv.1,hv.2,hw.1,hw.2,hx'.1,hx'.2]

theorem block_upper {R : ℕ} [NeZero R] (ho : Odd R) {z t : ℝ} (hz : z ≤ 12) (ht : 1 ≤ t) :
    blockKernel R z t t ≤ 1 := by
  unfold blockKernel signAvg pairAvg
  refine le_trans (sum_le_sum fun u _ => ?_) (stat_sum R).le
  exact mul_le_of_le_one_right (by unfold uniformWeight; positivity) (kernel_bound hz
    (one_le_mul_of_one_le_of_one_le (norm_min ho u) ht)
    (one_le_mul_of_one_le_of_one_le (norm_min ho (primitiveNeg u)) ht)).2

theorem block_lower {R : ℕ} [NeZero R] (ho : Odd R) {z t : ℝ} (hz : z ≤ 12) (ht : 1 ≤ t) :
    -1 ≤ blockKernel R z t t := by
  unfold blockKernel signAvg pairAvg
  have h : -1 = ∑ _ : Primitive R, uniformWeight R * (-1) := by
    rw [← sum_mul,stat_sum,one_mul]
  rw [h]
  exact sum_le_sum fun u _ => mul_le_mul_of_nonneg_left (kernel_bound hz
    (one_le_mul_of_one_le_of_one_le (norm_min ho u) ht)
    (one_le_mul_of_one_le_of_one_le (norm_min ho (primitiveNeg u)) ht)).1
    (by unfold uniformWeight; positivity)

theorem block_continuous (R : ℕ) [NeZero R] :
    Continuous (Function.uncurry (fun z t => blockKernel R z t t)) := by
  change Continuous (fun w : ℝ × ℝ => blockKernel R w.1 w.2 w.2)
  unfold blockKernel signAvg pairAvg
  apply continuous_finsetSum
  intro u _
  simp only [swapKernel,wideArm,innerTent,wideTent]
  fun_prop

private theorem inner_scale (p z x y : ℝ) {t : ℝ} (ht : 0 < t) :
    innerTent p z (x*t) (y*t) = t * innerTent p (z/t) x y := by
  unfold innerTent wideTent
  conv_lhs => rw [show z = t*(z/t) by field_simp]
  rw [mul_max_of_nonneg _ _ ht.le,mul_zero,mul_min_of_nonneg _ _ ht.le]
  congr 2 <;> ring

private theorem arm_scale (p q : ℕ) (z x y : ℝ) {t : ℝ} (ht : 0 < t) :
    wideArm p q z (x*t) (y*t) = t * wideArm p q (z/t) x y := by
  unfold wideArm
  rw [← mul_assoc (flatRatio q) x t,← mul_assoc (flatRatio q) y t,
    inner_scale _ _ _ _ ht,inner_scale _ _ _ _ ht]
  ring

theorem block_scale (R : ℕ) [NeZero R] (z : ℝ) {t : ℝ} (ht : 1 ≤ t) :
    blockKernel R z t t = t * blockKernel R (z/t) 1 1 := by
  have ht' : 0 < t := zero_lt_one.trans_le ht
  rw [blockKernel,blockKernel,sign_smul]
  simp only [mul_one,swapKernel,arm_scale _ _ _ _ _ ht',mul_sub]

end FareyProfile
#print axioms FareyProfile.block_floor
#print axioms FareyProfile.block_crt
#print axioms FareyProfile.block_no_marks
#print axioms FareyProfile.block_upper
#print axioms FareyProfile.block_lower
#print axioms FareyProfile.block_continuous
#print axioms FareyProfile.block_scale
