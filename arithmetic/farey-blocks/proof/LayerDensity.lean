import FactorCount
import LayerModel
import TiltProduct

/-! Exact density for all three-digit endpoints at a prime power.
On the unit branch, the last layer corresponds to a zero product of
the final two digits and has a different increment from the earlier layers.
-/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits Finset
open scoped Fin.CommRing

variable {p e : ℕ} [NeZero p]

private theorem terminal_increment (hp : p.Prime) (he : 0 < e) :
    (Fintype.card (Primitive (p^e)) : ℝ) * ((p^e : ℕ) : ℝ) / ((p^e:ℕ):ℝ)^3 =
      1-(1/(p:ℝ))^2 := by
  have hpos : 0 < (p:ℝ) := by exact_mod_cast hp.pos
  rw [primitive_card_real_four hp he, ← Nat.pow_pred_mul he]
  push_cast
  field_simp

private theorem ordinary_increment (hp : p.Prime) (he : 0 < e) :
    (Fintype.card (Primitive (p^e)) : ℝ) * ((p^e).totient : ℝ) / ((p^e:ℕ):ℝ)^3 =
      baseWeight (1/(p:ℝ)) := by
  have hpos : 0 < (p:ℝ) := by exact_mod_cast hp.pos
  rw [baseWeight, primitive_card_real_four hp he, Nat.totient_prime_pow hp he,
      Nat.cast_mul, Nat.cast_sub hp.one_lt.le, Nat.cast_one, ← Nat.pow_pred_mul he]
  push_cast
  field_simp

private theorem count_as_layer (hp : p.Prime) (he : 0 < e) (d : Fin (p^e)) :
    (Fintype.card (Primitive (p^e)) : ℝ) * (productCount (d+1) : ℝ) / ((p^e:ℕ):ℝ)^3 =
      layer p (d.val+1) e (baseWeight (1/(p:ℝ))) (1-(1/(p:ℝ))^2) := by
  have shift : d+1 = ((d.val+1:ℕ) : Fin (p^e)) := by
    rw [Nat.cast_add,Nat.cast_one,Fin.cast_val_eq_self]
  rw [product_count_pow hp he,layer,Nat.cast_add,Nat.cast_sum,mul_add,add_div,
    Finset.mul_sum,Finset.sum_div]
  apply congrArg₂ (· + ·)
  · refine sum_congr rfl fun j hj => ?_
    have hv : p^j ∣ (d+1).val ↔ p^j ∣ d.val+1 := by
      rw [shift,Fin.val_natCast,Nat.dvd_mod_iff (Nat.pow_dvd_pow p (mem_range.mp hj).le)]
    simp only [hv]
    split
    · exact ordinary_increment hp he
    · simp
  · have hz : d+1 = 0 ↔ p^e ∣ d.val+1 := by rw [shift,Fin.natCast_eq_zero]
    simp only [hz]
    split
    · exact terminal_increment hp he
    · simp

theorem layer_density (hp : p.Prime) (he : 0 < e) (x : Primitive (p^e)) :
    countDensity x =
      if p ∣ x.val.2.val then 1-(1/(p:ℝ))^2
      else layer p (x.val.2.val+1) e (baseWeight (1/(p:ℝ))) (1-(1/(p:ℝ))^2) := by
  unfold countDensity localCount
  split
  · rename_i hd
    rw [prime_power_nonunit_count hp he _ _ x.property hd,terminal_increment hp he]
  · rename_i hd
    have hu : IsUnit x.val.2 := by
      simpa only [Fin.cast_val_eq_self] using (prime_power_unit hp he x.val.2.val).mpr hd
    rw [unit_count _ _ hu,count_as_layer hp he]

end FareyProfile
#print axioms FareyProfile.layer_density
