import BlockReverse

noncomputable section
namespace FareyProfile
open Set

/-- Exact recursion for the rational breakpoint certificates.
Every positive exponent of the new prime gives the same action. -/
theorem block_fold {R p e : ℕ} [NeZero R] [NeZero p] (ho : Odd R)
    (hp : p.Prime) (h5 : 5 ≤ p) (he : 0 < e) (hc : R.Coprime (p^e))
    {z : ℝ} (hz : z ≤ 12) :
    blockKernel (R*p^e) z 1 1 =
      unitMass p * blockKernel R z 1 1 +
      flatMass p * flatRatio p * blockKernel R (z/flatRatio p) 1 1 := by
  have h : blockKernel (R*p^e) z 1 1 = signAvg (R*p^e) (swapKernel z) := by
    simp [blockKernel]
  rw [h,block_crt hc]
  have hw := (sparse_weights h5).2.2
  have hfold := sign_sparse (n:=1) hp h5 he (by decide) (Nat.coprime_one_right _)
    (blockKernel R z) (block_no_marks ho hz)
  rw [sign_one] at hfold
  simp only [mul_one] at hfold
  rw [hfold,block_scale R z hw,mul_assoc]

theorem positive_block_iff {R : ℕ} [NeZero R] (hor : Odd R) (sr : Squarefree R)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) (B : ℕ) :
    (∃ S : ℕ, admissibleTail R S B ∧ 0 < swapGap (R*S)) ↔
      ∃ z : ℝ, blockStart R < z ∧ z < 12 ∧ 0 < blockKernel R z 1 1 := by
  refine Iff.trans ?_ (block_open_test hor sr pr B (isOpen_Ioi (a:=(0:ℝ))))
  refine exists_congr fun S => and_congr_right fun hs => ?_
  have h5 : ∀ p ∈ S.primeFactors, 5 ≤ p := fun p hp => by have := hs.2.2.2.1 p hp; omega
  change 0 < swapGap (R*S) ↔ 0 < scaledGap R S
  rw [scaledGap,lt_div_iff₀ (diagMoment_pos h5),zero_mul,
    lt_div_iff₀ (gap_factor (R*S)).1,zero_mul]

end FareyProfile
#print axioms FareyProfile.block_fold
#print axioms FareyProfile.positive_block_iff
