import SparsePair
import WindowCrossing

/-!
A single surviving coordinate at 13 or 17 prevents negative signs in
the entire scalar window through 12. Above the crossing the descending
right branches give a joint affine lower bound for both scalar values.
-/
noncomputable section
namespace FareyProfile

private theorem obstruction_low {z t : ℝ} (hl : 32/3*t ≤ z) (hu : z ≤ 12*t)
    (ht : 1 ≤ t) :
    -(371/30*t-z)/154608960 ≤ swapArm 7 11 z t - swapArm 11 7 z t ∧
    (176/15*t-z)/9680832 - (371/30*t-z)/154608960 ≤
      swapArm 7 11 z t - swapArm 11 7 z t := by
  have h7 : 0 ≤ swapTent 7 z t := le_max_left _ _
  have h7f : 0 ≤ swapTent 7 z (11/(11-1)*t) := le_max_left _ _
  have h7r : ((19/2+7/(7-1))*(11/(11-1)*t)-z)/7 ≤ swapTent 7 z (11/(11-1)*t) := by
    refine le_trans (le_min ?_ le_rfl) (le_max_right _ _)
    norm_num
    linarith
  have h11 : swapTent 11 z t = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h11r : swapTent 11 z (7/(7-1)*t) ≤ ((19/2+11/(11-1))*(7/(7-1)*t)-z)/11 := by
    exact max_le (by norm_num; linarith) (min_le_right _ _)
  unfold swapArm
  norm_num at h7f h7r h11r ⊢
  constructor <;> linarith only [h7,h7f,h7r,h11,h11r]

theorem swap_obstruction_margin {p : ℕ} {z t : ℝ} (hp : p = 13 ∨ p = 17)
    (ht : 1 ≤ t) (hu : z ≤ 12) (hl : swapRoot*t ≤ z) :
    t/3500000000 ≤ unitMass p*(swapArm 7 11 z t - swapArm 11 7 z t) +
      flatMass p*(swapArm 7 11 z (flatRatio p*t) - swapArm 11 7 z (flatRatio p*t)) := by
  unfold swapRoot at hl
  have h1 := (obstruction_low (z:=z) (by linarith) (by linarith) ht).1
  have h2 : 1 ≤ flatRatio p*t ∧ 32/3*(flatRatio p*t) ≤ z ∧ z ≤ 12*(flatRatio p*t) := by
    rcases hp with rfl|rfl <;> norm_num [flatRatio] <;> constructor <;> first
      | linarith
      | constructor <;> linarith
  have h3 := (obstruction_low h2.2.1 h2.2.2 h2.1).2
  rcases hp with rfl|rfl <;> norm_num [unitMass,flatMass,flatRatio] at h3 ⊢ <;>
    linarith only [ht,hu,h1,h3]

private theorem obstruction_weights {p : ℕ} (hp : p = 13 ∨ p = 17) :
    0 < unitMass p ∧ 0 < flatMass p ∧ 1 ≤ flatRatio p := by
  rcases hp with rfl|rfl <;> norm_num [unitMass,flatMass,flatRatio]

private theorem obstruction_shift {p : ℕ} {z t : ℝ} (hp : p = 13 ∨ p = 17)
    (ht : 1 ≤ t) (hu : z ≤ swapRoot*t) :
    0 ≤ flatMass p*(swapArm 7 11 z (flatRatio p*t) - swapArm 11 7 z (flatRatio p*t)) := by
  obtain ⟨_,hm,hr⟩ := obstruction_weights hp
  have hs : t ≤ flatRatio p*t := le_mul_of_one_le_left (by linarith) hr
  exact mul_nonneg hm.le (sub_nonneg.mpr (swap_arm_nonneg (ht.trans hs)
    (hu.trans (mul_le_mul_of_nonneg_left hs (by norm_num [swapRoot])))))

theorem swap_obstruction_strict {p : ℕ} {z t : ℝ} (hp : p = 13 ∨ p = 17)
    (ht : 1 ≤ t) (hu : z ≤ 12) (hl : 19/2*t < z) :
    0 < unitMass p*(swapArm 7 11 z t - swapArm 11 7 z t) +
      flatMass p*(swapArm 7 11 z (flatRatio p*t) - swapArm 11 7 z (flatRatio p*t)) := by
  rcases lt_or_ge z (swapRoot*t) with h|h
  · exact add_pos_of_pos_of_nonneg
      (mul_pos (obstruction_weights hp).1 (sub_pos.mpr (swap_arm_before ht hl h)))
      (obstruction_shift hp ht h.le)
  exact lt_of_lt_of_le (by positivity) (swap_obstruction_margin hp ht hu h)

theorem swap_obstruction {p : ℕ} {z t : ℝ} (hp : p = 13 ∨ p = 17)
    (ht : 1 ≤ t) (hu : z ≤ 12) :
    0 ≤ unitMass p*(swapArm 7 11 z t - swapArm 11 7 z t) +
      flatMass p*(swapArm 7 11 z (flatRatio p*t) - swapArm 11 7 z (flatRatio p*t)) := by
  rcases le_total z (swapRoot*t) with h|h
  · exact add_nonneg (mul_nonneg (obstruction_weights hp).1.le (sub_nonneg.mpr
      (swap_arm_nonneg ht h))) (obstruction_shift hp ht h)
  exact le_trans (by positivity) (swap_obstruction_margin hp ht hu h)

end FareyProfile
#print axioms FareyProfile.swap_obstruction_margin
#print axioms FareyProfile.swap_obstruction_strict
#print axioms FareyProfile.swap_obstruction
