import PairSpread

/-! Bernoulli bounds on the spread and the density times the spread.
The number of prime factors may grow linearly with the larger base prime. -/
noncomputable section
namespace FareyProfile.Vary

private theorem spread_estimate {q : ℕ} {l : List ℕ} (hq : 127 ≤ q)
    (h : Seed.Valid l) (pr : ∀ p ∈ l, q < p) :
    (1-1/(q:ℝ))^l.length * spread l ≤ 1 ∧
    (1-(1/(q:ℝ))^2)^l.length ≤ floorDensity l.prod * spread l ∧
    floorDensity l.prod * spread l ≤ 1 ∧
    (l ≠ [] → floorDensity l.prod * spread l < 1) := by
  have hq' : (127:ℝ) ≤ q := by exact_mod_cast hq
  have hq0 : 0 < (q:ℝ) := by linarith
  have hi : 1/(q:ℝ) ≤ 1/127 := one_div_le_one_div_of_le (by norm_num) hq'
  have hk : 0 ≤ 1-(1/(q:ℝ))^2 := by
    linarith only [pow_le_pow_left₀ (by positivity) hi 2]
  induction l with
  | nil => simp [floorDensity,spread]
  | cons p l ih =>
    obtain ⟨hs,hl,hu,_⟩ := ih h.tail (fun r hr => pr r (List.mem_cons_of_mem p hr))
    have hp := pr p List.mem_cons_self
    have hp' : (q:ℝ) < p := by exact_mod_cast hp
    have hw : (1-1/(q:ℝ)) * flatRatio p ≤ 1 := by
      unfold flatRatio
      rw [← mul_div_assoc, div_le_iff₀ (by linarith : 0 < (p:ℝ)-1)]
      field_simp
      linarith
    have ha : 1/(p:ℝ) ≤ 1/q := one_div_le_one_div_of_le hq0 hp'.le
    have hb := sub_le_sub_left (pow_le_pow_left₀ (by positivity) ha 2) 1
    have hc := hk.trans hb
    have hd : 1-(1/(p:ℝ))^2 < 1 :=
      sub_lt_self _ (pow_pos (one_div_pos.mpr (by linarith : 0 < (p:ℝ))) _)
    have he : spread (p::l) = flatRatio p * spread l := by simp [spread]
    have hf : floorDensity (p::l).prod * spread (p::l) =
        (1-(1/(p:ℝ))^2) * (floorDensity l.prod * spread l) := by
      have ht := floorDensity_mul (h.pr p List.mem_cons_self).1 (by decide : 0 < 1)
        (Nat.pos_of_ne_zero h.tail.ne) h.cop
      rw [pow_one] at ht
      rw [List.prod_cons,he,ht,mul_mul_mul_comm,mul_comm _ (flatRatio p),
        flat_floor (by omega : 5 ≤ p)]
    have ht := lt_of_le_of_lt (mul_le_of_le_one_right hc hu) hd
    rw [hf,he,List.length_cons,pow_succ',pow_succ',mul_mul_mul_comm]
    refine ⟨?_,mul_le_mul hb hl (pow_nonneg hk _) hc,ht.le,fun _ => ht⟩
    have hpos : 0 ≤ (1-1/(q:ℝ)) * flatRatio p :=
      mul_nonneg (by linarith) (zero_le_one.trans (sparse_weights (by omega : 5 ≤ p)).2.2)
    exact (mul_le_of_le_one_right hpos hs).trans hw

theorem linear_budget {q : ℕ} {l : List ℕ} (hq : 127 ≤ q) (h : Seed.Valid l)
    (pr : ∀ p ∈ l, q < p) (hne : l ≠ []) (hlen : 20*l.length ≤ q)
    {ρ : ℝ} (hr : 106/10 < ρ) (hu : ρ ≤ 107/10) :
    ρ * spread l ≤ 114/10 ∧ 1055/100 ≤ floorDensity l.prod * (ρ * spread l) ∧
      floorDensity l.prod * (ρ * spread l) < ρ := by
  obtain ⟨hs,hl,_,ht⟩ := spread_estimate hq h pr
  have hq' : (127:ℝ) ≤ q := by exact_mod_cast hq
  have hn : 20*(l.length:ℝ) ≤ q := by exact_mod_cast hlen
  have hq0 : 0 < (q:ℝ) := by linarith
  have hi : 1/(q:ℝ) ≤ 1/127 := one_div_le_one_div_of_le (by norm_num) hq'
  have hi' : (1/(q:ℝ))^2 ≤ (1/127)^2 := pow_le_pow_left₀ (by positivity) hi 2
  have hn' : (l.length:ℝ)*(1/q) ≤ 1/20 := by
    rw [← mul_div_assoc, div_le_iff₀ hq0]
    linarith
  have hn'' : (l.length:ℝ)*(1/q)^2 ≤ (1/20)*(1/127) := by
    rw [pow_two,← mul_assoc]
    exact mul_le_mul hn' hi (by positivity) (by norm_num)
  have hB : 19/20 ≤ (1-1/(q:ℝ))^l.length := by
    rw [sub_eq_add_neg]
    exact le_trans (by linarith only [hn'])
      (one_add_mul_le_pow (by linarith : -2 ≤ -(1/(q:ℝ))) l.length)
  have hC : 2539/2540 ≤ (1-(1/(q:ℝ))^2)^l.length := by
    rw [sub_eq_add_neg]
    exact le_trans (by linarith only [hn''])
      (one_add_mul_le_pow (by linarith : -2 ≤ -((1/(q:ℝ))^2)) l.length)
  have hpos := nonneg_of_mul_nonneg_right
    ((by norm_num : (0:ℝ) ≤ 2539/2540).trans (hC.trans hl)) (floor_bounds _).1
  have hs' : spread l ≤ 20/19 := by
    linarith only [(mul_le_mul_of_nonneg_right hB hpos).trans hs]
  have hp : 0 < ρ := by linarith
  rw [mul_left_comm (floorDensity _)]
  refine ⟨?_,?_,mul_lt_of_lt_one_right hp (ht hne)⟩
  · exact le_trans (mul_le_mul_of_nonneg_left hs' hp.le)
      ((mul_le_mul_of_nonneg_right hu (by norm_num)).trans (by norm_num))
  exact le_trans (by norm_num : (1055:ℝ)/100 ≤ 106/10 * (2539/2540))
    (mul_le_mul hr.le (hC.trans hl) (by norm_num) hp.le)

end FareyProfile.Vary
#print axioms FareyProfile.Vary.linear_budget
