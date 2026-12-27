import Plateau

/-! A collision across distinct prime supports. We evaluate only three
pairs of densities at 3 and four at 5, applying the common sign after
multiplying local densities. -/
noncomputable section
namespace FareyProfile

private theorem three_pairs (F : ℝ → ℝ → ℝ) :
    pairAvg 3 F = 1/4 * F (8/9) (8/9) +
      3/8 * (F (40/27) (16/27) + F (16/27) (40/27)) := by
  refine (pair_layer_avg Nat.prime_three (show 0 < 1 by decide) (by decide) F).trans ?_
  norm_num [layerPair,layerMean,layerWeight,deltaTest,baseWeight]
  ring

private theorem five_pairs (F : ℝ → ℝ → ℝ) :
    pairAvg 5 F = 5/12 * F (96/125) (96/125) + 1/6 * F (24/25) (24/25) +
      5/24 * (F (216/125) (96/125) + F (96/125) (216/125)) := by
  refine (pair_layer_avg (by decide : Nat.Prime 5) (show 0 < 1 by decide) (by decide) F).trans ?_
  norm_num [layerPair,layerMean,layerWeight,deltaTest,baseWeight]
  ring

theorem distance_five : distance 5 3 = 31/300 := by
  have h := pairAvg_overlap (show 2 < 5 by decide)
  rw [five_pairs] at h
  norm_num [min_def] at h
  linarith

theorem distance_fifteen : distance 15 3 = 31/300 := by
  have h := pairAvg_overlap (show 2 < 5*3 by decide)
  rw [pairAvg_crt (by decide : Nat.Coprime 5 3),three_pairs] at h
  simp only [five_pairs] at h
  norm_num [min_def] at h
  linarith

theorem distance_twentyfive : distance 25 3 = 31/300 := by
  have hp : Nat.Prime 5 := by decide
  have h : distance 5 3 = distance 25 3 := by
    apply (product_tie hp (by decide) (show 0 < 1 by decide)
      (by decide : Nat.Coprime 5 1) (by decide)).mpr
    norm_num [liftOffset,floorDensity,hp.primeFactors,baseWeight]
  exact h.symm.trans distance_five

end FareyProfile
#print axioms FareyProfile.distance_five
#print axioms FareyProfile.distance_fifteen
#print axioms FareyProfile.distance_twentyfive
