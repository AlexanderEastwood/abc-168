import Plateau
import PositiveLift

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

def signAvg (n : ℕ) [NeZero n] (H : ℝ → ℝ → ℝ) :=
  pairAvg n fun x y => H (x/floorDensity n) (y/floorDensity n)

theorem sign_congr {n : ℕ} [NeZero n] (ho : Odd n) {H G : ℝ → ℝ → ℝ}
    (h : ∀ x y : ℝ, 1 ≤ x → 1 ≤ y → H x y = G x y) :
    signAvg n H = signAvg n G := by
  have h1 (u : Primitive n) : 1 ≤ countDensity u / floorDensity n :=
    (one_le_div (floor_bounds n).1).mpr (density_floor n (NeZero.pos n) ho u)
  unfold signAvg pairAvg
  apply sum_congr rfl
  intro x _
  dsimp only
  rw [h _ _ (h1 x) (h1 (primitiveNeg x))]

theorem sign_one (H : ℝ → ℝ → ℝ) : signAvg 1 H = H 1 1 := by
  have hd (u : Primitive 1) : countDensity u = 1 := by
    obtain ⟨v,hv,_⟩ := matched_one
    rw [show u = v from Subtype.ext (Subsingleton.elim _ _),hv]
  unfold signAvg pairAvg
  simp_rw [hd,show floorDensity 1 = 1 by simp [floorDensity],div_one]
  rw [← sum_mul,stat_sum,one_mul]

theorem sign_sub (n : ℕ) [NeZero n] (H G : ℝ → ℝ → ℝ) :
    signAvg n H - signAvg n G = signAvg n (fun x y => H x y - G x y) := by
  simp only [signAvg,pairAvg,mul_sub,sum_sub_distrib]

theorem sign_smul (n : ℕ) [NeZero n] (a : ℝ) (H : ℝ → ℝ → ℝ) :
    a * signAvg n H = signAvg n (fun x y => a * H x y) := by
  unfold signAvg pairAvg
  rw [mul_sum]
  apply sum_congr rfl
  intro i _
  ring

theorem sign_pow {p e n : ℕ} [NeZero p] [NeZero n] (hp : p.Prime) (he : 0 < e)
    (hc : Nat.Coprime (p^e) n) (H : ℝ → ℝ → ℝ) :
    signAvg (p^e*n) H = signAvg n (fun x y =>
      pairAvg (p^e) (fun a b => H (a/baseWeight (1/(p:ℝ))*x) (b/baseWeight (1/(p:ℝ))*y))) := by
  unfold signAvg
  rw [floorDensity_mul hp he (NeZero.pos _) ((Nat.coprime_pow_left_iff he p n).mp hc),pairAvg_crt hc]
  simp only [div_mul_div_comm]

theorem sign_three {n : ℕ} [NeZero n] (hc : Nat.Coprime 3 n) (H : ℝ → ℝ → ℝ) :
    signAvg (3*n) H = signAvg n (fun x y =>
      pairAvg 3 (fun a b => H (a/baseWeight (1/3)*x) (b/baseWeight (1/3)*y))) := by
  simpa using sign_pow (e:=1) Nat.prime_three (by decide) (by simpa using hc : Nat.Coprime (3^1) n) H

end FareyProfile
#print axioms FareyProfile.sign_congr
#print axioms FareyProfile.sign_one
#print axioms FareyProfile.sign_sub
#print axioms FareyProfile.sign_smul
#print axioms FareyProfile.sign_pow
#print axioms FareyProfile.sign_three
