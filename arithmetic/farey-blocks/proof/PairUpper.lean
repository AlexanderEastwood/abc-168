import PairCore

noncomputable section
namespace FareyProfile

/-- Three rational bounds suffice for each single factor. -/
private theorem slot {p : ℕ} {r a c : ℝ} (hp : 19 ≤ p)
    (hr : flatRatio p ≤ r) (hu : r ≤ 19/18)
    (ha : flatMass p ≤ a*unitMass p)
    (hc : swapSlope*(swapRoot*r-12) ≤ c/10^9) (hc0 : 0 ≤ c) :
    flatMass p ≤ a*unitMass p ∧ flatRatio p ≤ r ∧ coreGap 12 (flatRatio p) ≤ c/10^9 := by
  have hw := (sparse_weights (show 5 ≤ p by omega)).2.2
  refine ⟨ha,hr,(core_single_bound hw (hr.trans hu)).trans (max_le (by positivity) ?_)⟩
  apply le_trans _ hc
  exact mul_le_mul_of_nonneg_left
    (sub_le_sub (mul_le_mul_of_nonneg_left hr (by norm_num [swapRoot])) le_rfl) swap_slope_pos.le

private theorem slot19 {p : ℕ} (hp : 19 ≤ p) :
    flatMass p ≤ 60/1000*unitMass p ∧ flatRatio p ≤ 19/18 ∧ coreGap 12 (flatRatio p) ≤ 33/10^9 := by
  have hp' : (19:ℝ) ≤ p := by exact_mod_cast hp
  have h1 : 0 < (p:ℝ)-1 := by linarith
  have h2 : 0 < (p:ℝ)+1 := by positivity
  refine slot (by omega) ?_ (by norm_num) ?_ (by norm_num [swapSlope,swapRoot]) (by norm_num)
  · rw [flatRatio,div_le_iff₀ h1]
    linarith
  rw [flatMass,unitMass,show (p:ℝ)^2-1 = ((p:ℝ)-1)*((p:ℝ)+1) by ring]
  field_simp
  nlinarith [sq_nonneg ((p:ℝ) - 19)]

private theorem slot23 {p : ℕ} (hp : 23 ≤ p) :
    flatMass p ≤ 48/1000*unitMass p ∧ flatRatio p ≤ 23/22 ∧ coreGap 12 (flatRatio p) ≤ 22/10^9 := by
  have hp' : (23:ℝ) ≤ p := by exact_mod_cast hp
  have h1 : 0 < (p:ℝ)-1 := by linarith
  have h2 : 0 < (p:ℝ)+1 := by positivity
  refine slot (by omega) ?_ (by norm_num) ?_ (by norm_num [swapSlope,swapRoot]) (by norm_num)
  · rw [flatRatio,div_le_iff₀ h1]
    linarith
  rw [flatMass,unitMass,show (p:ℝ)^2-1 = ((p:ℝ)-1)*((p:ℝ)+1) by ring]
  field_simp
  nlinarith [sq_nonneg ((p:ℝ) - 23)]

private theorem slot29 {p : ℕ} (hp : 29 ≤ p) :
    flatMass p ≤ 38/1000*unitMass p ∧ flatRatio p ≤ 29/28 ∧ coreGap 12 (flatRatio p) ≤ 11/10^9 := by
  have hp' : (29:ℝ) ≤ p := by exact_mod_cast hp
  have h1 : 0 < (p:ℝ)-1 := by linarith
  have h2 : 0 < (p:ℝ)+1 := by positivity
  refine slot (by omega) ?_ (by norm_num) ?_ (by norm_num [swapSlope,swapRoot]) (by norm_num)
  · rw [flatRatio,div_le_iff₀ h1]
    linarith
  rw [flatMass,unitMass,show (p:ℝ)^2-1 = ((p:ℝ)-1)*((p:ℝ)+1) by ring]
  field_simp
  nlinarith [sq_nonneg ((p:ℝ) - 29)]

private theorem slot37 {p : ℕ} (hp : 37 ≤ p) :
    flatMass p ≤ 29/1000*unitMass p ∧ flatRatio p ≤ 37/36 ∧ coreGap 12 (flatRatio p) ≤ 2/10^9 := by
  have hp' : (37:ℝ) ≤ p := by exact_mod_cast hp
  have h1 : 0 < (p:ℝ)-1 := by linarith
  have h2 : 0 < (p:ℝ)+1 := by positivity
  refine slot (by omega) ?_ (by norm_num) ?_ (by norm_num [swapSlope,swapRoot]) (by norm_num)
  · rw [flatRatio,div_le_iff₀ h1]
    linarith
  rw [flatMass,unitMass,show (p:ℝ)^2-1 = ((p:ℝ)-1)*((p:ℝ)+1) by ring]
  field_simp
  nlinarith [sq_nonneg ((p:ℝ) - 37)]

private theorem combined {p q : ℕ} (hp : 5 ≤ p) (hq : 5 ≤ q)
    {a b c d r s : ℝ}
    (ha : flatMass p ≤ a*unitMass p ∧ flatRatio p ≤ r ∧ coreGap 12 (flatRatio p) ≤ c/10^9)
    (hb : flatMass q ≤ b*unitMass q ∧ flatRatio q ≤ s ∧ coreGap 12 (flatRatio q) ≤ d/10^9)
    (hrs : r*s ≤ 19/18*(37/36)) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (hmargin : a*c + b*d + a*b*80 < 237/100) : pairCore p q 12 < 0 := by
  obtain ⟨up,vp,wp⟩ := sparse_weights hp
  obtain ⟨uq,vq,wq⟩ := sparse_weights hq
  have hr : 0 < r := zero_lt_one.trans_le (wp.trans ha.2.1)
  have hc' := core_double_bound (one_le_mul_of_one_le_of_one_le wp wq)
    ((mul_le_mul ha.2.1 hb.2.1 (zero_le_one.trans wq) hr.le).trans hrs)
  have b1 := mul_le_mul_of_nonneg_left core_unit_bound (mul_pos up uq).le
  have b2 := mul_le_mul_of_nonneg_left
    (mul_le_mul_of_nonneg_left ha.2.2 vp.le |>.trans
      (mul_le_mul_of_nonneg_right ha.1 (by positivity))) uq.le
  have b3 := mul_le_mul_of_nonneg_left
    (mul_le_mul_of_nonneg_left hb.2.2 vq.le |>.trans
      (mul_le_mul_of_nonneg_right hb.1 (by positivity))) up.le
  have b4 := mul_le_mul_of_nonneg_left hc' (mul_pos vp vq).le |>.trans
    (mul_le_mul_of_nonneg_right (mul_le_mul ha.1 hb.1 vq.le (vp.le.trans ha.1)) (by norm_num))
  have h := mul_lt_mul_of_pos_right hmargin (mul_pos up uq)
  unfold pairCore
  linarith only [b1,b2,b3,b4,h]

theorem pair_negative {p q : ℕ} (h : 19 ≤ p ∧ 37 ≤ q ∨ 23 ≤ p ∧ 29 ≤ q) :
    pairCore p q 12 < 0 := by
  rcases h with ⟨hp,hq⟩ | ⟨hp,hq⟩
  · exact combined (by omega) (by omega) (slot19 hp) (slot37 hq)
      (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  exact combined (by omega) (by omega) (slot23 hp) (slot29 hq)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num)

end FareyProfile
#print axioms FareyProfile.pair_negative
