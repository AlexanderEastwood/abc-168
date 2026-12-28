import PairFamily
/-! A uniform contraction and a quantitative power estimate. -/
noncomputable section
namespace FareyProfile.Growth
open Vary

private theorem ratio_pow {q p : ℕ} (hq : 127 ≤ q) (hp : q < p) :
    (flatRatio p)^q ≤ 11/4 := by
  have h : (q:ℝ)+1 ≤ p := by exact_mod_cast hp
  have hq' : (127:ℝ) ≤ q := by exact_mod_cast hq
  have h1 : 0 < (p:ℝ)-1 := by linarith
  have h2 : (0:ℝ) ≤ flatRatio p := zero_le_one.trans (sparse_weights (by omega : 5 ≤ p)).2.2
  have hw : flatRatio p = 1/((p:ℝ)-1) + 1 := by
    unfold flatRatio
    field_simp
    ring
  have h3 : (q:ℝ)*(1/(p-1:ℝ)) ≤ 1 := by
    rw [← mul_div_assoc,div_le_iff₀ h1]
    linarith
  apply le_trans (pow_le_pow_left₀ h2 (hw.trans_le (Real.add_one_le_exp _)) q)
  rw [← Real.exp_nat_mul]
  exact (Real.exp_le_exp.mpr h3).trans (Real.exp_one_lt_d9.le.trans (by norm_num))

theorem weights {q : ℕ} (hq : 127 ≤ q) (p : ℕ) (hp : q < p) :
    (baseWeight (1/(p:ℝ)))^3 ≤ unitMass p + flatMass p * flatRatio p ∧
    (baseWeight (1/(p:ℝ)))^19 * (unitMass p + flatMass p * flatRatio p * (flatRatio p)^(3*q)) ≤ 1 := by
  have h : (127:ℝ) < p := by exact_mod_cast (lt_of_le_of_lt hq hp)
  have h0 : (0:ℝ) < p := by linarith
  have h1 : 0 < (p:ℝ)-1 := by linarith
  have h2 : 0 < (p:ℝ)^2-1 := by nlinarith
  have h3 : (p:ℝ)^2-1 = (p+1)*(p-1) := by ring
  have h4 : flatMass p * flatRatio p = (p:ℝ)/(p^2-1:ℝ) := by
    rw [flatMass,flatRatio,h3]
    field_simp
  rw [unitMass,h4]
  constructor
  · have hx : 1/(p:ℝ) ≤ 1/127 := one_div_le_one_div_of_le (by norm_num) h.le
    have ha : baseWeight (1/(p:ℝ)) ≤ 1 - 1/(p:ℝ) :=
      mul_le_of_le_one_left (by linarith) (sub_le_self _ (sq_nonneg _))
    have hn : 0 ≤ baseWeight (1/(p:ℝ)) := by
      have : 0 < 1/(p:ℝ) := by positivity
      unfold baseWeight
      exact mul_nonneg (by nlinarith) (by linarith)
    apply le_trans (pow_le_pow_left₀ hn ha 3)
    rw [← add_div,le_div_iff₀ h2]
    field_simp
    have hh : (0:ℝ) ≤ (p-3:ℝ)*p^3 := mul_nonneg (by linarith) (by positivity)
    have hh' : (0:ℝ) ≤ (p-3:ℝ)*p := mul_nonneg (by linarith) h0.le
    nlinarith
  · have hx : 1/(p:ℝ) ≤ 1/127 := one_div_le_one_div_of_le (by norm_num) h.le
    have ht : 0 < 1/(p:ℝ) := by positivity
    have ha : baseWeight (1/(p:ℝ)) ≤ 1 - 1/(p:ℝ) :=
      mul_le_of_le_one_left (by linarith) (sub_le_self _ (sq_nonneg _))
    have hn : 0 ≤ baseWeight (1/(p:ℝ)) := by
      unfold baseWeight
      exact mul_nonneg (by nlinarith) (by linarith)
    have hr : flatRatio p ^ (3*q) ≤ (11/4:ℝ)^3 := by
      rw [mul_comm 3 q,pow_mul]
      have hw : 0 ≤ flatRatio p := zero_le_one.trans (sparse_weights (by omega : 5 ≤ p)).2.2
      exact pow_le_pow_left₀ (by positivity) (ratio_pow hq hp) _
    have hu : (p:ℝ)*(p-3)/(p^2-1) + p/(p^2-1:ℝ)*(11/4)^3 ≤ 1+19/(p:ℝ) := by
      rw [div_mul_eq_mul_div,← add_div,div_le_iff₀ h2]
      field_simp
      nlinarith
    have hi : 1+19/(p:ℝ) ≤ (1+1/(p:ℝ))^19 := by
      have hb := one_add_mul_le_pow (show (-2:ℝ) ≤ 1/(p:ℝ) by linarith) 19
      norm_num at hb
      convert hb using 1 <;> ring
    apply le_trans (mul_le_mul_of_nonneg_left
      ((add_le_add le_rfl (mul_le_mul_of_nonneg_left hr (div_nonneg h0.le h2.le))).trans
        (hu.trans hi)) (pow_nonneg hn 19))
    rw [← mul_pow]
    exact pow_le_one₀ (by positivity) (by nlinarith)

set_option exponentiation.threshold 600 in
theorem power_small {q : ℕ} (hq : 127 ≤ q) :
    (4/10^10:ℝ)*(107/114)^(3*q) < 1/(240*(q:ℝ)^7) * (19/24)^22 := by
  have hpos : (0:ℝ) < q := by exact_mod_cast (show (0:ℕ) < q by omega)
  rw [div_mul_eq_mul_div (1:ℝ),one_mul,lt_div_iff₀ (by positivity)]
  clear hpos
  induction q, hq using Nat.le_induction with
  | base => norm_num
  | succ n hn ih =>
    have hr : (127:ℝ) ≤ n := by exact_mod_cast hn
    have hs : ((n:ℝ)+1)^7 ≤ (11/10:ℝ) * n^7 := by
      calc
        _ ≤ (128/127*(n:ℝ))^7 :=
          pow_le_pow_left₀ (by positivity) (by linarith) _
        _ ≤ _ := by rw [mul_pow]; gcongr; norm_num
    push_cast
    rw [Nat.mul_succ,pow_add]
    calc
      _ ≤ (4/10^10:ℝ)*(107/114)^(3*n) * (240*(n:ℝ)^7) := by
        have ha : (107/114)^3 * ((n:ℝ)+1)^7 ≤ (n:ℝ)^7 := by
          linarith [show (0:ℝ) ≤ (n:ℝ)^7 by positivity]
        linarith only [mul_le_mul_of_nonneg_left ha (by positivity : 0 ≤ (107/114:ℝ)^(3*n))]
      _ < _ := ih

end FareyProfile.Growth
#print axioms FareyProfile.Growth.weights
#print axioms FareyProfile.Growth.power_small
