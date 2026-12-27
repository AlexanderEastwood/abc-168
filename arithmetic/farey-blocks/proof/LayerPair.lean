import LayerStep
import LayerDensity
import LayerExpectation
import GapGlue

/-! Compute the joint law of the local likelihood and its sign reverse
against any two-variable test. The ordinary and nonunit contributions
do not change when the exponent increases. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits Finset
open scoped Fin.CommRing
variable {p e : ℕ} [NeZero p]

private theorem div_neg_second (hp : p.Prime) (he : 0 < e) (x : Primitive (p^e)) :
    p ∣ (primitiveNeg x).val.2.val ↔ p ∣ x.val.2.val := by
  change p ∣ (-x.val.2).val ↔ _
  rw [← not_iff_not,← prime_power_unit hp he,← prime_power_unit hp he,
    Fin.cast_val_eq_self,Fin.cast_val_eq_self]
  exact ⟨fun h => by simpa using h.neg,fun h => h.neg⟩

private theorem pair_layer_point (hp : p.Prime) (he : 0 < e) (ho : 2 < p)
    (F : ℝ → ℝ → ℝ) (x : Primitive (p^e)) :
    let r := 1/(p:ℝ)
    let b := baseWeight r
    let c := 1-r^2
    let d (y : Primitive (p^e)) := layer p (y.val.2.val+1) e b c
    F (countDensity x) (countDensity (primitiveNeg x)) =
      F b b + (if p ∣ x.val.2.val then F c c - F b b else 0) +
        (F (d x) b - F b b) + (F b (d (primitiveNeg x)) - F b b) := by
  intro r b c d
  rw [layer_density hp he x,layer_density hp he (primitiveNeg x)]
  simp only [div_neg_second hp he x]
  change F (if p ∣ x.val.2.val then c else d x)
    (if p ∣ x.val.2.val then c else d (primitiveNeg x)) = _
  by_cases h : p ∣ x.val.2.val
  · have hn (z : Primitive (p^e)) (hz : p ∣ z.val.2.val) : d z = b :=
      layer_ordinary he (fun hd => hp.not_dvd_one ((Nat.dvd_add_right hz).mp hd)) _ _
    rw [ite_eq_left h,ite_eq_left h,ite_eq_left h,hn x h,
      hn _ ((div_neg_second hp he x).mpr h)]
    ring
  rw [ite_eq_right h,ite_eq_right h,ite_eq_right h]
  by_cases h₁ : p ∣ x.val.2.val + 1
  · have hf : marked p (primitiveNeg x) = false :=
      (site hp he ho).disj x (decide_eq_true h₁)
    have h₂ : ¬ p ∣ (primitiveNeg x).val.2.val + 1 := of_decide_eq_false hf
    rw [show d (primitiveNeg x) = b from layer_ordinary he h₂ b c]
    ring
  rw [show d x = b from layer_ordinary he h₁ b c]
  ring

theorem pair_layer_avg (hp : p.Prime) (he : 0 < e) (ho : 2 < p) (F : ℝ → ℝ → ℝ) :
    pairAvg (p^e) F =
      layerPair F (1/(p:ℝ)) (baseWeight (1/(p:ℝ))) (1-(1/(p:ℝ))^2) e := by
  let r := 1/(p:ℝ)
  let b := baseWeight r
  let c := 1-r^2
  let d (x : Primitive (p^e)) := layer p (x.val.2.val+1) e b c
  have pt (x : Primitive (p^e)) :
      uniformWeight (p^e) * F (countDensity x) (countDensity (primitiveNeg x)) =
        uniformWeight (p^e) * F b b +
        (if p ∣ x.val.2.val then uniformWeight (p^e) else 0)*(F c c-F b b) +
        uniformWeight (p^e)*(F (d x) b - F b b) +
        uniformWeight (p^e)*(F b (d (primitiveNeg x)) - F b b) := by
    rw [pair_layer_point hp he ho F x]
    simp only [mul_add, mul_ite, ite_mul, zero_mul, mul_zero]
    rfl
  have hneg : ∑ x, uniformWeight (p^e) * (F b (d (primitiveNeg x)) - F b b) =
      layerMean (F b) r b c e :=
    (Equiv.sum_comp (orient false) (fun x : Primitive (p^e) =>
      uniformWeight (p^e) * (F b (d x) - F b b))).trans (layer_expectation hp he (F b) b c)
  have hpos : ∑ x, uniformWeight (p^e)*(F (d x) b - F b b) =
      layerMean (fun t => F t b) r b c e :=
    layer_expectation hp he (fun t => F t b) b c
  unfold pairAvg
  simp_rw [pt]
  rw [sum_add_distrib,sum_add_distrib,sum_add_distrib,hpos,hneg,← sum_mul,
    stat_sum,one_mul,← sum_mul,nonunit_mass hp he]
  rfl

end FareyProfile
#print axioms FareyProfile.pair_layer_avg
