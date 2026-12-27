import DeepMark
import LayerModel

/-! The expectation of a test of the local density uses only the nested mark
probabilities. The formula also covers index zero, which is always marked. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits Finset

theorem layer_expectation {p e : ℕ} [NeZero p] (hp : p.Prime) (he : 0 < e)
    (g : ℝ → ℝ) (b c : ℝ) :
    (∑ x : Primitive (p^e), uniformWeight (p^e) *
      (g (layer p (x.val.2.val+1) e b c) - g b)) =
      layerMean g (1/(p:ℝ)) b c e := by
  have marked (j : ℕ) (hje : j ≤ e) (v : ℝ) :
      (∑ x : Primitive (p^e), uniformWeight (p^e) *
        (if p^j ∣ x.val.2.val+1 then v else 0)) = layerWeight (1/(p:ℝ)) j * v := by
    have hmass :
        (∑ x : Primitive (p^e), if p^j ∣ x.val.2.val+1 then uniformWeight (p^e) else 0) =
          layerWeight (1/(p:ℝ)) j := by
      by_cases hj : j = 0
      · simp only [hj, pow_zero, one_dvd, ite_true, stat_sum, layerWeight]
      · rw [layerWeight, ite_eq_right hj, deep_mark_mass hp he j (Nat.pos_of_ne_zero hj) hje]
    rw [← hmass, sum_mul]
    simp only [mul_ite, ite_mul, mul_zero, zero_mul]
  simp only [apply_layer, mul_add, mul_sum, sum_add_distrib, layerMean]
  rw [← sum_mul, stat_sum, one_mul, sum_comm, marked e le_rfl]
  have hs (j : ℕ) (hj : j ∈ range e) := marked j (mem_range.mp hj).le (deltaTest g b b j)
  rw [sum_congr rfl hs]

end FareyProfile
#print axioms FareyProfile.layer_expectation
