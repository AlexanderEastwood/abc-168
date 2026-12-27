import PairWindow

/-! Exact affine pieces of the base kernel and two secant bounds. -/
noncomputable section
namespace FareyProfile.Seed

theorem seg0 {x : ℝ} (hl : 29/3 ≤ x) (hu : x ≤ 209/20) :
    233866151164800 * coreGap x 1 = (2192773316) - (205528380)*x := by
  have h0 : swapTent 7 x 1 = ((19/2+7/(7-1))*1-x)/7 := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  have h1 : swapTent 7 x (11/(11-1)*1) = 0 := by
    apply max_eq_left
    apply min_le_of_left_le
    norm_num
    linarith
  have h2 : swapTent 11 x 1 = ((19/2+11/(11-1))*1-x)/11 := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  have h3 : swapTent 11 x (7/(7-1)*1) = 0 := by
    apply max_eq_left
    apply min_le_of_left_le
    norm_num
    linarith
  rw [coreGap,swapArm,swapArm,h0,h1,h2,h3]
  ring

theorem seg1 {x : ℝ} (hl : 209/20 ≤ x) (hu : x ≤ 53/5) :
    233866151164800 * coreGap x 1 = (678088661) - (60582480)*x := by
  have h0 : swapTent 7 x 1 = ((19/2+7/(7-1))*1-x)/7 := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  have h1 : swapTent 7 x (11/(11-1)*1) = (1-1/7)*(x-(19/2)*(11/(11-1)*1)) := by
    unfold swapTent
    rw [min_eq_left (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  have h2 : swapTent 11 x 1 = ((19/2+11/(11-1))*1-x)/11 := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  have h3 : swapTent 11 x (7/(7-1)*1) = 0 := by
    apply max_eq_left
    apply min_le_of_left_le
    norm_num
    linarith
  rw [coreGap,swapArm,swapArm,h0,h1,h2,h3]
  ring

theorem seg2 {x : ℝ} (hl : 53/5 ≤ x) (hu : x ≤ 319/30) :
    233866151164800 * coreGap x 1 = (752913425) - (67641420)*x := by
  have h0 : swapTent 7 x 1 = ((19/2+7/(7-1))*1-x)/7 := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  have h1 : swapTent 7 x (11/(11-1)*1) = (1-1/7)*(x-(19/2)*(11/(11-1)*1)) := by
    unfold swapTent
    rw [min_eq_left (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  have h2 : swapTent 11 x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h3 : swapTent 11 x (7/(7-1)*1) = 0 := by
    apply max_eq_left
    apply min_le_of_left_le
    norm_num
    linarith
  rw [coreGap,swapArm,swapArm,h0,h1,h2,h3]
  ring

theorem seg3 {x : ℝ} (hl : 319/30 ≤ x) (hu : x ≤ 32/3) :
    233866151164800 * coreGap x 1 = (2551047840) - (236744970)*x := by
  have h0 : swapTent 7 x 1 = ((19/2+7/(7-1))*1-x)/7 := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  have h1 : swapTent 7 x (11/(11-1)*1) = ((19/2+7/(7-1))*(11/(11-1)*1)-x)/7 := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  have h2 : swapTent 11 x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h3 : swapTent 11 x (7/(7-1)*1) = 0 := by
    apply max_eq_left
    apply min_le_of_left_le
    norm_num
    linarith
  rw [coreGap,swapArm,swapArm,h0,h1,h2,h3]
  ring

theorem seg4 {x : ℝ} (hl : 32/3 ≤ x) (hu : x ≤ 133/12) :
    233866151164800 * coreGap x 1 = (283449760) - (24157650)*x := by
  have h0 : swapTent 7 x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h1 : swapTent 7 x (11/(11-1)*1) = ((19/2+7/(7-1))*(11/(11-1)*1)-x)/7 := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  have h2 : swapTent 11 x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h3 : swapTent 11 x (7/(7-1)*1) = 0 := by
    apply max_eq_left
    apply min_le_of_left_le
    norm_num
    linarith
  rw [coreGap,swapArm,swapArm,h0,h1,h2,h3]
  ring

theorem seg5 {x : ℝ} (hl : 133/12 ≤ x) (hu : x ≤ 56/5) :
    233866151164800 * coreGap x 1 = (451099585) - (39283950)*x := by
  have h0 : swapTent 7 x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h1 : swapTent 7 x (11/(11-1)*1) = ((19/2+7/(7-1))*(11/(11-1)*1)-x)/7 := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  have h2 : swapTent 11 x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h3 : swapTent 11 x (7/(7-1)*1) = (1-1/11)*(x-(19/2)*(7/(7-1)*1)) := by
    unfold swapTent
    rw [min_eq_left (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  rw [coreGap,swapArm,swapArm,h0,h1,h2,h3]
  ring

theorem seg6 {x : ℝ} (hl : 56/5 ≤ x) (hu : x ≤ 176/15) :
    233866151164800 * coreGap x 1 = (264743569) - (22645020)*x := by
  have h0 : swapTent 7 x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h1 : swapTent 7 x (11/(11-1)*1) = ((19/2+7/(7-1))*(11/(11-1)*1)-x)/7 := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  have h2 : swapTent 11 x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h3 : swapTent 11 x (7/(7-1)*1) = ((19/2+11/(11-1))*(7/(7-1)*1)-x)/11 := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  rw [coreGap,swapArm,swapArm,h0,h1,h2,h3]
  ring

theorem seg7 {x : ℝ} (hl : 176/15 ≤ x) (hu : x ≤ 12/1) :
    233866151164800 * coreGap x 1 = (-18706191) - (-1512630)*x := by
  have h0 : swapTent 7 x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h1 : swapTent 7 x (11/(11-1)*1) = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h2 : swapTent 11 x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have h3 : swapTent 11 x (7/(7-1)*1) = ((19/2+11/(11-1))*(7/(7-1)*1)-x)/11 := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith),max_eq_right (by norm_num; linarith)]
  rw [coreGap,swapArm,swapArm,h0,h1,h2,h3]
  ring

private def sec (a b s : ℝ) : Prop :=
  ∀ {x y : ℝ}, a ≤ x → x ≤ y → y ≤ b → coreGap y 1 - coreGap x 1 ≤ s*(y-x)

private theorem glue {a b c s : ℝ} (l : sec a b s) (r : sec b c s) : sec a c s := by
  intro x y hx hxy hy
  rcases le_total y b with hb|hb
  · exact l hx hxy hb
  rcases le_total b x with ha|ha
  · exact r ha hxy hy
  linarith only [l hx ha le_rfl, r le_rfl hb hy]

private theorem s0 : sec (29/3) (209/20) ((-96)/10^9) := by
  intro x y hx hxy hy
  linarith only [seg0 hx (hxy.trans hy), seg0 (hx.trans hxy) hy, hxy]

private theorem s1 : sec (209/20) (53/5) ((-96)/10^9) := by
  intro x y hx hxy hy
  linarith only [seg1 hx (hxy.trans hy), seg1 (hx.trans hxy) hy, hxy]

private theorem s2 : sec (53/5) (319/30) ((-96)/10^9) := by
  intro x y hx hxy hy
  linarith only [seg2 hx (hxy.trans hy), seg2 (hx.trans hxy) hy, hxy]

private theorem s3 : sec (319/30) (32/3) ((-96)/10^9) := by
  intro x y hx hxy hy
  linarith only [seg3 hx (hxy.trans hy), seg3 (hx.trans hxy) hy, hxy]

private theorem s4 : sec (32/3) (133/12) ((-96)/10^9) := by
  intro x y hx hxy hy
  linarith only [seg4 hx (hxy.trans hy), seg4 (hx.trans hxy) hy, hxy]

private theorem s5 : sec (133/12) (56/5) ((-96)/10^9) := by
  intro x y hx hxy hy
  linarith only [seg5 hx (hxy.trans hy), seg5 (hx.trans hxy) hy, hxy]

private theorem s6 : sec (56/5) (176/15) ((-96)/10^9) := by
  intro x y hx hxy hy
  linarith only [seg6 hx (hxy.trans hy), seg6 (hx.trans hxy) hy, hxy]

private theorem s7 : sec (176/15) (12/1) (7/10^9) := by
  intro x y hx hxy hy
  linarith only [seg7 hx (hxy.trans hy), seg7 (hx.trans hxy) hy, hxy]

theorem slope_low {x y : ℝ} (hx : 29/3 ≤ x) (hxy : x ≤ y) (hy : y ≤ 176/15) :
    coreGap y 1 - coreGap x 1 ≤ (-96)/10^9*(y-x) :=
  glue s0 (glue s1 (glue s2 (glue s3 (glue s4 (glue s5 s6))))) hx hxy hy

theorem slope_high {x y : ℝ} (hx : 29/3 ≤ x) (hxy : x ≤ y) (hy : y ≤ 12) :
    coreGap y 1 - coreGap x 1 ≤ 7/10^9*(y-x) := by
  have h : sec (29/3) (176/15) (7/10^9) := by
    intro a b ha hab hb
    linarith only [slope_low ha hab hb, hab]
  exact glue h s7 hx hxy (by simpa using hy)

end FareyProfile.Seed
#print axioms FareyProfile.Seed.slope_high
#print axioms FareyProfile.Seed.slope_low
