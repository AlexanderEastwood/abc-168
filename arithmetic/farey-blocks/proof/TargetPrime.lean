import SparsePair
import WindowCrossing
import Profile

/-!
Choose the normalized score after adjoining a prescribed prime. From
23 onward a single formula puts both surviving profiles on the affine
arms. At 19 an explicit rational target handles the different arm.
-/
noncomputable section
namespace FareyProfile

private theorem target_affine {p : ℕ} {z : ℝ} (hp : (1:ℝ) < p)
    (hl : 56/5*flatRatio p ≤ z) (hu : z ≤ 176/15) :
    unitMass p*(swapArm 7 11 z 1 - swapArm 11 7 z 1) +
      flatMass p*(swapArm 7 11 z (flatRatio p) - swapArm 11 7 z (flatRatio p)) =
    swapSlope * (swapRoot - (z-swapRoot)*((p:ℝ)^2-2*p-1))/((p:ℝ)^2-1) := by
  have h₁ : 0 < (p:ℝ)-1 := by linarith
  have h₂ : 0 < (p:ℝ)+1 := by linarith
  have hw : 1 ≤ flatRatio p := by
    rw [flatRatio,le_div_iff₀ h₁]
    linarith
  rw [swap_arm_line (t:=1) le_rfl (by linarith) (by linarith),
    swap_arm_line hw hl (by linarith)]
  rw [unitMass,flatMass,flatRatio,
    show (p:ℝ)^2-1 = ((p:ℝ)+1)*((p:ℝ)-1) by ring]
  field_simp
  ring

private theorem target_large {p : ℕ} (h : 23 ≤ p) :
    ∃ z : ℝ, 19/2 < z*baseWeight (1/(p:ℝ)) ∧ z*baseWeight (1/(p:ℝ)) < swapRoot ∧
      z < 12 ∧ unitMass p*(swapArm 7 11 z 1 - swapArm 11 7 z 1) +
        flatMass p*(swapArm 7 11 z (flatRatio p) - swapArm 11 7 z (flatRatio p)) < 0 := by
  have hp : (23:ℝ) ≤ p := by exact_mod_cast h
  have hp0 : 0 < (p:ℝ) := by linarith
  have hp1 : 0 < (p:ℝ)-1 := by linarith
  have hp2 : 0 < (p:ℝ)^2-1 := by nlinarith
  let x := 1/((p:ℝ)-1)
  let z := swapRoot + 3/4*x
  let r := 1/(p:ℝ)
  have hx : 0 < x := by unfold x; positivity
  have hx' : x ≤ 1/22 := one_div_le_one_div_of_le (by norm_num) (by linarith)
  have hr : 0 < r := by unfold r; positivity
  have hr' : r ≤ 1/23 := one_div_le_one_div_of_le (by norm_num) hp
  have hz : 11 < z := by unfold z; linarith only [hx,swap_root_bounds.1]
  have hw : flatRatio p = 1+x := by
    unfold flatRatio x
    field_simp
    ring
  have hl : 56/5*flatRatio p ≤ z := by
    rw [hw]
    unfold z swapRoot
    linarith only [hx']
  have hu : z ≤ 176/15 := by
    unfold z swapRoot
    linarith only [hx']
  refine ⟨z,?_,?_,by linarith only [hu],?_⟩
  · have hb : 9/10 ≤ baseWeight r := by
      unfold baseWeight
      nlinarith [show 0 ≤ r^3 by positivity]
    have hm := mul_lt_mul_of_pos_right hz (show (0:ℝ) < 9/10 by norm_num)
    exact lt_trans (by norm_num) (hm.trans_le (mul_le_mul_of_nonneg_left hb (by linarith)))
  · have hb : baseWeight r ≤ 1-r :=
      mul_le_of_le_one_left (by linarith) (sub_le_self _ (sq_nonneg _))
    refine lt_of_le_of_lt (mul_le_mul_of_nonneg_left hb (by linarith : 0 ≤ z)) ?_
    have hxr : x*(1-r) = r := by
      unfold x r
      field_simp
    unfold z
    linarith only [hxr,mul_lt_mul_of_pos_right swap_root_bounds.1 hr,hr]
  · rw [target_affine (by linarith) hl hu]
    refine div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg swap_slope_pos (sub_neg.mpr ?_)) hp2
    rw [show z-swapRoot = 3/4/((p:ℝ)-1) by unfold z x; ring,
      div_mul_eq_mul_div,lt_div_iff₀ hp1]
    nlinarith [mul_lt_mul_of_pos_right swap_root_bounds.2 hp1]

theorem target_prime {p : ℕ} (hp : p.Prime) (h : 19 ≤ p) :
    ∃ z : ℝ, 19/2 < z*baseWeight (1/(p:ℝ)) ∧ z*baseWeight (1/(p:ℝ)) < swapRoot ∧
      z < 12 ∧ unitMass p*(swapArm 7 11 z 1 - swapArm 11 7 z 1) +
        flatMass p*(swapArm 7 11 z (flatRatio p) - swapArm 11 7 z (flatRatio p)) < 0 := by
  by_cases h23 : 23 ≤ p
  · exact target_large h23
  have h19 : p = 19 := by
    interval_cases p <;> first | rfl | norm_num at hp
  subst p
  refine ⟨296/25,?_⟩
  norm_num [baseWeight,swapRoot,unitMass,flatMass,flatRatio,swapArm,swapTent,max_def,min_def]

end FareyProfile
#print axioms FareyProfile.target_prime
