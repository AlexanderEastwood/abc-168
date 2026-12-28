import PairTransfer

/-! An endpoint test alone can incorrectly classify a singleton for a different pair. -/
noncomputable section
namespace FareyProfile.Vary

def pair1113 : Pair := ⟨11, 13, by decide, by decide, by decide, by decide⟩

private theorem unfold17 {z : ℝ} (hz : z ≤ 12) :
    H pair1113 17 z =
      unitMass 17 * H pair1113 1 z +
      flatMass 17 * flatRatio 17 * H pair1113 1 (z / flatRatio 17) := by
  simpa only [Nat.mul_one] using H_cons pair1113 (R := 1) (r := 17)
    odd_one (by decide) (by decide) (by decide) hz

theorem endpoint_counterexample :
    0 < H pair1113 17 12 ∧
    H pair1113 17 (23/2) < 0 ∧
    19/2 < floorDensity 17 * (23/2) ∧
    floorDensity 17 * (23/2) < 12 ∧
    0 < H pair1113 1 (floorDensity 17 * (23/2)) := by
  have hd : floorDensity 17 = 4608/4913 := by
    rw [floorDensity,(by decide : Nat.Prime 17).primeFactors,Finset.prod_singleton]
    norm_num [baseWeight]
  rw [hd,unfold17 le_rfl,unfold17 (by norm_num : (23:ℝ)/2 ≤ 12)]
  norm_num [H_one,pair1113,unitMass,flatMass,flatRatio,swapArm,swapTent]

theorem positive_endpoint_reverses (B : ℕ) :
    0 < H pair1113 17 12 ∧ Reverses pair1113 17 B := by
  obtain ⟨h,hn,hl,_,hp⟩ := endpoint_counterexample
  have h17 : Nat.Prime 17 := by decide
  refine ⟨h,reverses pair1113 (by decide) h17.squarefree ?_
    (by norm_num : (23:ℝ)/2 < 12) hl hn hp B⟩
  rw [h17.primeFactors]
  simp [pair1113]

end FareyProfile.Vary
#print axioms FareyProfile.Vary.endpoint_counterexample
#print axioms FareyProfile.Vary.positive_endpoint_reverses
