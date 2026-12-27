import BlockMoment
import BlockWeights
import BlockKernel
import WindowCrossing

/-!
For an affine diagonal on the whole interval of surviving scales,
the first moment and total mass suffice to compute the block action.
-/
noncomputable section
namespace FareyProfile

theorem sign_affine {n : ℕ} [NeZero n] (ho : Odd n)
    (ht : ∀ p ∈ n.primeFactors, 5 ≤ p) (H : ℝ → ℝ → ℝ) (hf : noMarks H)
    {A B : ℝ} (hd : ∀ t : ℝ, 1 ≤ t → t * floorDensity n ≤ 1 → H t t = A*t-B) :
    signAvg n H = A * diagMoment n - B * diagMass n := by
  refine @odd_induction (fun m => ∀ [NeZero m], (∀ p ∈ m.primeFactors, 5 ≤ p) →
    ∀ G : ℝ → ℝ → ℝ, noMarks G → ∀ X Y : ℝ,
    (∀ t : ℝ, 1 ≤ t → t * floorDensity m ≤ 1 → G t t = X*t-Y) →
    signAvg m G = X * diagMoment m - Y * diagMass m) ?_ ?_
    n (NeZero.pos n) ho _ ht H hf A B hd
  · intro _ _ G _ X Y hg
    rw [sign_one,hg 1 le_rfl (by simp [floorDensity])]
    simp [diagMoment,diagMass]
  intro p e m hp _ he hm hom hc ih _ hpr G hg X Y hdg
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero m := ⟨hm.ne'⟩
  rw [Nat.primeFactors_mul (pow_ne_zero e hp.ne_zero) hm.ne',
    Nat.primeFactors_pow p he.ne',hp.primeFactors,Finset.singleton_union] at hpr
  have h5 := hpr p (Finset.mem_insert_self _ _)
  have hw := (sparse_weights h5).2.2
  rw [sign_sparse hp h5 he hom hc G hg,diagMoment_mul hp he hm hc,
    diagMass_mul hp he hm hc,← mul_assoc X,← mul_assoc Y]
  refine ih (fun q hq => hpr q (Finset.mem_insert_of_mem hq))
    (foldPrime p G) (fold_no_marks h5 hg) _ _ ?_
  intro t ht' htf
  have ht0 := zero_le_one.trans ht'
  have hflat : (flatRatio p*t) * floorDensity (p^e*m) ≤ 1 := by
    calc
      (flatRatio p*t) * floorDensity (p^e*m) =
          (flatRatio p * baseWeight (1/(p:ℝ))) * (t * floorDensity m) := by
        rw [floorDensity_mul hp he hm ((Nat.coprime_pow_left_iff he p m).mp hc)]
        ring
      _ ≤ 1 := by
        rw [flat_floor h5]
        exact (mul_le_of_le_one_left (mul_nonneg ht0 (floor_bounds m).1.le)
          (sub_le_self _ (sq_nonneg _))).trans htf
  have hunit := (mul_le_mul_of_nonneg_right (le_mul_of_one_le_left ht0 hw)
    (floor_bounds _).1.le).trans hflat
  rw [foldPrime,hdg t ht' hunit,hdg _ (one_le_mul_of_one_le_of_one_le hw ht') hflat]
  ring

theorem block_affine {R : ℕ} [NeZero R] (ho : Odd R) (pr : ∀ q ∈ R.primeFactors, 11 < q)
    {z : ℝ} (hl : 56/5 ≤ floorDensity R * z) (hu : z ≤ 176/15) :
    blockKernel R z 1 1 = swapSlope * (swapRoot * diagMoment R - z * diagMass R) := by
  simp only [blockKernel,mul_one]
  rw [mul_sub,← mul_assoc,← mul_assoc]
  refine sign_affine ho (fun p h => by have := pr p h; omega) _
    (kernel_zero (by linarith)) ?_
  intro t ht htf
  have hl' : 56/5*t ≤ z := by
    apply le_of_mul_le_mul_left _ (floor_bounds R).1
    linarith only [htf,hl]
  have hu' : z ≤ 176/15*t := hu.trans (le_mul_of_one_le_right (by norm_num) ht)
  rw [kernel_diag,swap_arm_line ht hl' hu']
  ring

end FareyProfile
#print axioms FareyProfile.sign_affine
#print axioms FareyProfile.block_affine
