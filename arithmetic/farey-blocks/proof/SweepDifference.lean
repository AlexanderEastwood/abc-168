import SweepArm
import CrossCap

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

def swapKernel (z x y : ℝ) := wideArm 7 11 z x y - wideArm 11 7 z x y

theorem kernel_diag (z t : ℝ) :
    swapKernel z t t = swapArm 7 11 z t - swapArm 11 7 z t := by
  rw [swapKernel,arm_diag,arm_diag]
  norm_num

theorem kernel_zero {z : ℝ} (hz : z ≤ 12) : noMarks (swapKernel z) := by
  intro x y h
  rw [swapKernel,arm_zero (p:=7) (q:=11) (by decide) (by decide) hz _ _ h,
    arm_zero (p:=11) (q:=7) (by decide) (by decide) hz _ _ h,sub_zero]

theorem swap_coprime {p T : ℕ} (ht : 0 < T) (htail : ∀ q ∈ T.primeFactors, 11 < q)
    (hp : p.Prime) (hb : p ≤ 11) : p.Coprime T :=
  hp.coprime_iff_not_dvd.mpr (fun h => hb.not_gt
    (htail p (Nat.mem_primeFactors.mpr ⟨hp,h,ht.ne'⟩)))

theorem swap_difference {T : ℕ} [NeZero T] (ho : Odd T)
    (htail : ∀ p ∈ T.primeFactors, 11 < p) (hz : 2/floorDensity (swapBase T) ≤ 12) :
    walk3 (swapLeft T) - walk3 (swapRight T) = floorDensity (swapBase T)*(3/8) *
      signAvg T (swapKernel (2/floorDensity (swapBase T))) := by
  have h3 := swap_coprime (NeZero.pos T) htail Nat.prime_three (by decide)
  have hp : Nat.Prime 7 := by decide
  have hq : Nat.Prime 11 := by decide
  have h7 := swap_coprime (NeZero.pos T) htail hp (by decide)
  have h11 := swap_coprime (NeZero.pos T) htail hq le_rfl
  have hL : 7^6*(3*(11^6*T)) = swapBase T := by unfold swapBase; ring
  have hR : 11^6*(3*(7^6*T)) = swapBase T := by unfold swapBase; ring
  have left := arm_lift hp (by decide) hq (by decide) ho
    (Nat.Coprime.mul_right (by decide) (Nat.Coprime.mul_right (by decide) h7))
    (Nat.Coprime.mul_right (by decide) h3) (h11.pow_left 6) (by rwa [hL])
  have right := arm_lift hq (by decide) hp (by decide) ho
    (Nat.Coprime.mul_right (by decide) (Nat.Coprime.mul_right (by decide) h11))
    (Nat.Coprime.mul_right (by decide) h3) (h7.pow_left 6) (by rwa [hR])
  rw [hL,show 7^7*(3*(11^6*T)) = swapLeft T by unfold swapLeft; ring] at left
  rw [hR,show 11^7*(3*(7^6*T)) = swapRight T by unfold swapRight; ring] at right
  unfold swapKernel
  rw [← sign_sub,mul_sub,← left,← right]
  ring

end FareyProfile
#print axioms FareyProfile.kernel_diag
#print axioms FareyProfile.kernel_zero
#print axioms FareyProfile.swap_coprime
#print axioms FareyProfile.swap_difference
