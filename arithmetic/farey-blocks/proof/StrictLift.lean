import LowChain
import CoreBounds

/-! The exponent-lift test reduces to one product over the distinct primes.
The only special tail factor is 3, where the ordinary branches collide. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits
variable {p k m e : ℕ} [NeZero p] [NeZero m]

theorem strict_lift (hp : p.Prime) (ho : 2 < p) (cop : p.Coprime (3^k*m))
    (hm : Odd m) (hc : Nat.Coprime 3 m) (he : 0 < e) :
    distance (p^e*(3^k*m)) 3 < distance (p^(e+1)*(3^k*m)) 3 ↔
    baseWeight (1/(p:ℝ))*(((e:ℝ)+1)*coreX k+coreY k)*floorDensity m < 2 := by
  let b := baseWeight (1/(p:ℝ))
  let c := 1-(1/(p:ℝ))^2
  let a := b*(((e:ℝ)+1)*coreX k+coreY k)
  let w := c*coreX k
  have hb : 0 < b := lt_of_lt_of_le (by norm_num) (power_bounds ho).2.2.2
  have hg := power_strict_iff hp he ho cop
  dsimp only at hg
  rw [hg]
  constructor
  · rintro ⟨z,hz,_⟩
    have h := mul_le_mul_of_nonneg_left (core_min hm hc he z) hb.le
    dsimp only [b] at h
    linarith only [h,hz]
  intro h
  obtain ⟨h5,hd,j,hj,hq,hw⟩ := core_bounds hp ho cop hm hc he
  change 2 < (a+w)*(7/8) at hd
  change 2 < w*(7/8)*j at hw
  have hf := flat_lower m hm h5
  have hd' : 2 < (a+w)*flatDensity m :=
    hd.trans_le (mul_le_mul_of_nonneg_left hf (by linarith))
  have hw' : 2 < ((a+w)*flatDensity m-a*flatDensity m)*j := by
    have hwpos : 0 < w*(7/8) := pos_of_mul_pos_left (by linarith : 0 < w*(7/8)*j)
      (by positivity)
    rw [add_mul,add_sub_cancel_left]
    exact hw.trans_le (mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left hf (by linarith)) (by positivity))
  change a * floorDensity m < 2 at h
  rw [floor_eq_flat_low,← mul_assoc] at h
  obtain ⟨T,hT,hT₁,hT₂⟩ := low_chain hj m.primeFactors hq _ _ hd' hw' h
  obtain ⟨z,hz,hz'⟩ := core_at (k := k) hc
    (matched_subset m (NeZero.pos m) hm h5 T hT)
  refine ⟨z,?_⟩
  rw [hz,hz']
  dsimp only [a,b,w,c] at hT₁ hT₂
  constructor
  · linarith only [hT₁]
  · linarith only [hT₂]

end FareyProfile
#print axioms FareyProfile.strict_lift
