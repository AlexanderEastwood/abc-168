import StrictLift

/-! A single product test for every positive odd tail. -/
noncomputable section
namespace FareyProfile

def liftOffset (N : ℕ) : ℝ :=
  if 3 ∣ N then (if 9 ∣ N then 3 else 7/2) else 2

private theorem offset_core {m : ℕ} (h : ¬ 3 ∣ m) (k e : ℕ) :
    ((e:ℝ)+liftOffset (3^k*m))*coreX k =
      ((e:ℝ)+1)*coreX k + coreY k := by
  match k with
  | 0 => simp [liftOffset,h,coreX,coreY]; ring
  | 1 =>
    have hn : ¬ 9 ∣ 3*m := fun hd => h (Nat.dvd_of_mul_dvd_mul_left
      (by norm_num : 0 < 3) (show 3*3 ∣ 3*m from hd))
    norm_num [liftOffset,coreX,coreY,threeOther,hn]
    ring
  | k+2 =>
    have h9 : 9 ∣ 3^(k+2)*m := dvd_mul_of_dvd_left
      (Nat.pow_dvd_pow 3 (show 2 ≤ k+2 by omega)) _
    have h3 : 3 ∣ 3^(k+2)*m := dvd_trans (by norm_num : 3 ∣ 9) h9
    simp only [liftOffset,ite_eq_left h3,ite_eq_left h9,coreX,coreY,threeOther,
      ite_eq_right (show k+2 ≠ 0 by omega),ite_eq_right (show k+2 ≠ 1 by omega)]
    ring

private theorem floor_core {m : ℕ} (hm : 0 < m) (hc : Nat.Coprime 3 m) (k : ℕ) :
    floorDensity (3^k*m) = coreX k*floorDensity m := by
  by_cases h : k = 0
  · simp [h,coreX]
  rw [floorDensity_mul Nat.prime_three (Nat.pos_of_ne_zero h) hm hc,coreX,ite_eq_right h]
  norm_num [baseWeight]

variable {p e N : ℕ} [NeZero p] [NeZero N]

theorem product_test (hp : p.Prime) (ho : 2 < p) (he : 0 < e)
    (cop : p.Coprime N) (hN : Odd N) :
    distance (p^e*N) 3 < distance (p^(e+1)*N) 3 ↔
      ((e:ℝ)+liftOffset N)*floorDensity (p*N) < 2 := by
  obtain ⟨k,m,h,rfl⟩ := Nat.exists_eq_pow_mul_and_not_dvd (NeZero.ne N) 3 (by norm_num)
  have hm : 0 < m := Nat.pos_of_ne_zero fun hz =>
    NeZero.ne (3^k*m) (by rw [hz,mul_zero])
  let : NeZero m := ⟨hm.ne'⟩
  have hc := Nat.prime_three.coprime_iff_not_dvd.mpr h
  rw [strict_lift hp ho cop (Nat.odd_mul.mp hN).2 hc he]
  have hf := floorDensity_mul hp (show 0 < 1 by decide) (NeZero.pos (3^k*m)) cop
  rw [pow_one] at hf
  rw [hf,floor_core hm hc]
  have ht := offset_core h k e
  rw [mul_left_comm _ (baseWeight _), ← mul_assoc _ (coreX _),ht,mul_assoc]

end FareyProfile
#print axioms FareyProfile.product_test
