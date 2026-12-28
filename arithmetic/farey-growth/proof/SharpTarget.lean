import PairFamily

/-! Every feasible block has room to move the target into the sign-change
region while keeping the starting score strictly below the first root. -/
noncomputable section
namespace FareyProfile.Growth
open Vary

private theorem spread_product {l : List ℕ} (h : Seed.Valid l) :
    1 ≤ spread l ∧ floorDensity l.prod ≤ (floorDensity l.prod * spread l)^2 ∧
    floorDensity l.prod * spread l ≤ 1 ∧
    (l ≠ [] → floorDensity l.prod * spread l < 1) := by
  induction l with
  | nil => simp [floorDensity,spread]
  | cons p l ih =>
    obtain ⟨hs,hl,hu,_⟩ := ih h.tail
    obtain ⟨hprime,hp⟩ := h.pr p List.mem_cons_self
    have hp' : (11:ℝ) < p := by exact_mod_cast hp
    have h5 : 5 ≤ p := by omega
    have ha : 1/(p:ℝ) ≤ 1/11 := one_div_le_one_div_of_le (by norm_num) hp'.le
    have hb : 0 < 1/(p:ℝ) := one_div_pos.mpr (by linarith)
    have hc : 0 ≤ 1-(1/(p:ℝ))^2 := by nlinarith
    have hd : 1-(1/(p:ℝ))^2 < 1 := sub_lt_self _ (pow_pos hb _)
    have hm : baseWeight (1/(p:ℝ)) ≤ (1-(1/(p:ℝ))^2)^2 := by
      rw [baseWeight,pow_two (1-(1/(p:ℝ))^2)]
      exact mul_le_mul_of_nonneg_left (by nlinarith) hc
    have he : spread (p::l) = flatRatio p * spread l := by simp [spread]
    have ht := floorDensity_mul hprime (by decide : 0 < 1)
      (Nat.pos_of_ne_zero h.tail.ne) h.cop
    rw [pow_one] at ht
    have hf : floorDensity (p::l).prod * spread (p::l) =
        (1-(1/(p:ℝ))^2) * (floorDensity l.prod * spread l) := by
      rw [List.prod_cons,he,ht,mul_mul_mul_comm,mul_comm _ (flatRatio p),flat_floor h5]
    have hw := lt_of_le_of_lt (mul_le_of_le_one_right hc hu) hd
    rw [hf,he,List.prod_cons,ht,mul_pow]
    exact ⟨one_le_mul_of_one_le_of_one_le (sparse_weights h5).2.2 hs,
      mul_le_mul hm hl (floor_bounds _).1.le (sq_nonneg _),hw.le,fun _ => hw⟩

theorem target {l : List ℕ} (h : Seed.Valid l) (hne : l ≠ [])
    (hf : 19/24 < floorDensity l.prod) {ρ : ℝ} (h1 : 106/10 < ρ) (h2 : ρ ≤ 107/10) :
    ∃ x : ℝ, x < 12 ∧ 19/2 < floorDensity l.prod * x ∧ floorDensity l.prod * x < ρ ∧
      min (ρ * spread l) (114/10) ≤ x ∧ x ≤ 115/10 * spread l := by
  obtain ⟨hs,hl,_,ht⟩ := spread_product h
  have hf0 := (floor_bounds l.prod).1
  have hs0 := zero_lt_one.trans_le hs
  have hh := mul_pos hf0 hs0
  have hb : 5/6 < floorDensity l.prod * spread l := by nlinarith only [hl,hf,hh]
  have hm : max (19/2 / floorDensity l.prod) (min (ρ*spread l) (114/10)) <
      min (min 12 (ρ / floorDensity l.prod)) (115/10 * spread l) := by
    apply max_lt
    · refine lt_min (lt_min ?_ ?_) ?_
      · rw [div_lt_iff₀ hf0]
        linarith
      · exact div_lt_div_of_pos_right (by linarith) hf0
      rw [div_lt_iff₀ hf0]
      linarith only [hb]
    refine lt_min (lt_min (min_lt_of_right_lt (by norm_num)) (min_lt_of_left_lt ?_))
      (min_lt_of_right_lt (by linarith))
    rw [lt_div_iff₀ hf0,mul_assoc,mul_comm (spread l)]
    exact mul_lt_of_lt_one_right (by linarith) (ht hne)
  obtain ⟨x,hx,hy⟩ := exists_between hm
  obtain ⟨hxl,hxm⟩ := max_lt_iff.mp hx
  obtain ⟨hy',hys⟩ := lt_min_iff.mp hy
  obtain ⟨hyu,hyr⟩ := lt_min_iff.mp hy'
  rw [div_lt_iff₀ hf0,mul_comm x] at hxl
  rw [lt_div_iff₀ hf0,mul_comm x] at hyr
  exact ⟨x,hyu,hxl,hyr,hxm.le,hys.le⟩

end FareyProfile.Growth
#print axioms FareyProfile.Growth.target
