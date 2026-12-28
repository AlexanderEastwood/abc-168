import GapMeanDef

/-! Normalization and ordered comparisons for endpoint averages. -/
noncomputable section
namespace FareyProfile.Seed

private theorem normalize_prob {p : ℕ} (hp : 11 < p) :
    (unitMass p + flatMass p)*(1-prob p) = unitMass p ∧
    (unitMass p + flatMass p)*prob p = flatMass p := by
  have hx : (11:ℝ) < p := by exact_mod_cast hp
  have h₁ : 0 < (p:ℝ)^2-1 := by nlinarith
  have h₂ : 0 < (p:ℝ)*((p:ℝ)-2)-1 := by nlinarith
  have hv : (unitMass p + flatMass p)*prob p = flatMass p := by
    unfold unitMass flatMass prob
    field_simp
    ring
  exact ⟨by rw [mul_sub,mul_one,hv]; ring,hv⟩

private theorem mean_norm {l : List ℕ} (hl : Valid l) :
    ∃ M : ℝ, 0 < M ∧ ∀ t : ℝ, 1 ≤ t → t * H l.prod (12/t) = M * mean J l t := by
  induction l with
  | nil => exact ⟨1,zero_lt_one,fun t _ => by simp [H_one,J,mean]⟩
  | cons p l ih =>
    have hp := (hl.pr p List.mem_cons_self).2
    obtain ⟨hu,hv,hw⟩ := sparse_weights (show 5 ≤ p by omega)
    obtain ⟨he,he'⟩ := normalize_prob hp
    obtain ⟨M,hm,hi⟩ := ih hl.tail
    refine ⟨M*(unitMass p + flatMass p),mul_pos hm (add_pos hu hv),?_⟩
    intro t ht
    rw [H_cons hl (div_le_self (by norm_num) ht),mean,div_div]
    calc
      _ = unitMass p * (t*H l.prod (12/t)) +
          flatMass p * ((t*flatRatio p)*H l.prod (12/(t*flatRatio p))) := by ring
      _ = (unitMass p + flatMass p)*(1-prob p)*(M*mean J l t) +
          (unitMass p + flatMass p)*prob p*(M*mean J l (t*flatRatio p)) := by
        rw [he,he',hi t ht,hi _ (one_le_mul_of_one_le_of_one_le ht hw)]
      _ = _ := by ring

theorem mean_neg_iff {l : List ℕ} (hl : Valid l) : mean J l 1 < 0 ↔ H l.prod 12 < 0 := by
  obtain ⟨M,hm,hi⟩ := mean_norm hl
  have he := hi 1 le_rfl
  rw [one_mul,div_one] at he
  rw [he]
  exact ⟨mul_neg_of_pos_of_neg hm,fun h => neg_of_mul_neg_right h hm.le⟩

theorem mean_neg {l : List ℕ} (hl : Valid l) (h : mean J l 1 < 0) : H l.prod 12 < 0 :=
  (mean_neg_iff hl).mp h

theorem mean_swap (p : ℕ) (l : List ℕ) (t : ℝ) :
    mean J (p::l) t = mean (mean J [p]) l t := by
  induction l generalizing t with
  | nil => rfl
  | cons q l ih =>
    rw [mean,mean,mean,mean,← ih,← ih,mean,mean]
    rw [mul_right_comm t (flatRatio p) (flatRatio q)]
    ring

private theorem prob_bounds {p : ℕ} (hp : 11 < p) : 0 ≤ prob p ∧ prob p ≤ 1 := by
  have hx : (11:ℝ) < p := by exact_mod_cast hp
  have hd : 0 < (p:ℝ)^2-2*p-1 := by nlinarith
  rw [prob]
  exact ⟨div_nonneg (by linarith) hd.le,(div_le_one hd).mpr (by nlinarith)⟩

private theorem mean_order {b p : ℕ} (hb : 11 < b) (h : b ≤ p) :
    prob p ≤ prob b ∧ flatRatio p ≤ flatRatio b := by
  have hx : (11:ℝ) < b := by exact_mod_cast hb
  have hy : (b:ℝ) ≤ p := by exact_mod_cast h
  have hx' : 0 < (b:ℝ)-1 := by linarith
  have hy' : 0 < (p:ℝ)-1 := by linarith
  have hd : 0 < (p:ℝ)^2-2*p-1 := by nlinarith
  have he : 0 < (b:ℝ)^2-2*b-1 := by nlinarith
  rw [prob,prob,flatRatio,flatRatio,div_le_div_iff₀ hd he,div_le_div_iff₀ hy' hx']
  refine ⟨?_,by nlinarith⟩
  have ha := mul_nonneg (sub_nonneg.mpr hy)
    (add_nonneg (mul_pos hy' hx').le (by norm_num : (0:ℝ) ≤ 2))
  linarith only [ha]

/-- Split into masses 1-prob b, prob b-prob p and prob p. All are
nonnegative. In the middle term only the upper argument is enlarged. -/
private theorem mean_compare {f g : ℝ → ℝ}
    (h : ∀ u v : ℝ, 1 ≤ u → u ≤ v → f u ≤ g v)
    {l bs : List ℕ} (hb : BoundedBy bs l) (hv : Valid bs)
    {u v : ℝ} (hu : 1 ≤ u) (huv : u ≤ v) : mean f l u ≤ mean g bs v := by
  induction hb generalizing u v with
  | nil bs =>
    rw [mean]
    induction bs generalizing v with
    | nil => exact h u v hu huv
    | cons b bs ih =>
      have hbig := (hv.pr b List.mem_cons_self).2
      obtain ⟨h0,h1⟩ := prob_bounds hbig
      have hw := (sparse_weights (show 5 ≤ b by omega)).2.2
      have hv' := (zero_le_one.trans hu).trans huv
      have hw' := huv.trans (le_mul_of_one_le_right hv' hw)
      rw [mean]
      linarith only [mul_le_mul_of_nonneg_left (ih hv.tail huv) (sub_nonneg.mpr h1),
        mul_le_mul_of_nonneg_left (ih hv.tail hw') h0]
  | @cons b p bs ps hbp _ ih =>
    have hbig := (hv.pr b List.mem_cons_self).2
    have h0 := (prob_bounds (hbig.trans_le hbp)).1
    have h1 := (prob_bounds hbig).2
    obtain ⟨hm,hw⟩ := mean_order hbig hbp
    have hw1 := (sparse_weights (show 5 ≤ p by omega)).2.2
    have hu' := one_le_mul_of_one_le_of_one_le hu hw1
    have hv' := (zero_le_one.trans hu).trans huv
    have h₀ := ih hv.tail hu huv
    have h₁ := ih hv.tail hu (huv.trans (le_mul_of_one_le_right hv' (hw1.trans hw)))
    have h₂ := ih hv.tail hu' (mul_le_mul huv hw (zero_le_one.trans hw1) hv')
    rw [mean,mean]
    linarith only [mul_le_mul_of_nonneg_left h₀ (sub_nonneg.mpr h1),
      mul_le_mul_of_nonneg_left h₁ (sub_nonneg.mpr hm),mul_le_mul_of_nonneg_left h₂ h0]

theorem mean_le {f g : ℝ → ℝ} (h : ∀ u v : ℝ, 1 ≤ u → u ≤ v → f u ≤ g v)
    {l bs : List ℕ} (hb : BoundedBy bs l) (hv : Valid bs) :
    mean f l 1 ≤ mean g bs 1 :=
  mean_compare h hb hv le_rfl le_rfl

private theorem density_cons {p : ℕ} {l : List ℕ} (hl : Valid (p::l)) :
    floorDensity (p::l).prod = baseWeight (1/(p:ℝ)) * floorDensity l.prod := by
  have hnot : p ∉ l.toFinset := fun h => (List.nodup_cons.mp hl.nd).1 (List.mem_toFinset.mp h)
  rw [floorDensity,floorDensity,hl.factors,hl.tail.factors,List.toFinset_cons,
    Finset.prod_insert hnot]

theorem density_le {l bs : List ℕ} (hb : BoundedBy bs l) (hl : Valid l) (hv : Valid bs) :
    floorDensity bs.prod ≤ floorDensity l.prod := by
  induction hb with
  | nil bs =>
    have ha : 0 ≤ alpha bs.prod := Finset.sum_nonneg fun _ _ => by positivity
    have he := (floor_bounds bs.prod).2.trans (Real.exp_le_one_iff.mpr (neg_nonpos.mpr ha))
    simpa [floorDensity] using he
  | @cons b p bs ps hbp _ ih =>
    have hbig := (hv.pr b List.mem_cons_self).2
    have hx : 0 < (b:ℝ) := by exact_mod_cast (hv.pr b List.mem_cons_self).1.pos
    have hy : (b:ℝ) ≤ p := by exact_mod_cast hbp
    have ht := one_div_le_one_div_of_le hx hy
    have hs := pow_le_pow_left₀ (by positivity) ht 2
    have hb' := (power_bounds (show 2 < b by omega)).2.1
    have hp' := (power_bounds (show 2 < p by omega)).2.2.1
    have hw : baseWeight (1/(b:ℝ)) ≤ baseWeight (1/(p:ℝ)) :=
      mul_le_mul (sub_le_sub_left hs 1) (sub_le_sub_left ht 1)
        (sub_nonneg.mpr hb'.le) (by linarith)
    have hpos : 0 ≤ baseWeight (1/(p:ℝ)) :=
      le_trans (by norm_num) (power_bounds (show 2 < p by omega)).2.2.2
    rw [density_cons hv,density_cons hl]
    exact mul_le_mul hw (ih hl.tail hv.tail) (floor_bounds _).1.le hpos

end FareyProfile.Seed
#print axioms FareyProfile.Seed.mean_neg_iff
#print axioms FareyProfile.Seed.mean_neg
#print axioms FareyProfile.Seed.mean_swap
#print axioms FareyProfile.Seed.mean_le
#print axioms FareyProfile.Seed.density_le
