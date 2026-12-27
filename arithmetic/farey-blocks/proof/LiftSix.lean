import SignAverage
import CapEdge

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

def wideTent (p z x y : ℝ) :=
  max 0 (min ((1-1/p)*(z-7*x-y)) (((7+p/(p-1))*x+y-z)/p))

theorem wide_value {p x : ℝ} (hp : 2 < p) (hx : 0 < x) (y z : ℝ) :
    callGap (1/p) 7 (p/(p-1)) z x y = wideTent p z x y := by
  have hp' : 0 < p := by linarith
  have hw : 0 < p/(p-1) := div_pos hp' (by linarith)
  have h := clipGap_tent (one_div_pos.mpr hp') ((div_lt_one hp').mpr (by linarith : (1:ℝ)<p))
    (show 7*x < (7+p/(p-1))*x by nlinarith) (z-y)
  rw [clip_positive] at h
  rw [callGap,wideTent,sub_right_comm z (7*x),sub_right_comm z ((7+p/(p-1))*x),
    sub_right_comm z ((7+1/p*(p/(p-1)))*x)]
  rw [show (7+1/p*(p/(p-1)))*x = (1-1/p)*(7*x)+1/p*((7+p/(p-1))*x) by ring,h]
  rw [show 1/p*((7+p/(p-1))*x-(z-y))=((7+p/(p-1))*x+y-z)/p by ring]


theorem six_lift {p N : ℕ} [NeZero p] [NeZero N] (hp : p.Prime) (ho : 2 < p)
    (cop : p.Coprime N) (hn : Odd N) :
    let F := floorDensity (p^6*N)
    walk3 (p^7*N) - walk3 (p^6*N) =
      F*(1/((p:ℝ)^6-(p:ℝ)^4)) * signAvg N (wideTent p (2/F)) := by
  intro F
  have hf : 0 < F := (floor_bounds _).1
  have hb : 0 < baseWeight (1/(p:ℝ)) := lt_of_lt_of_le (by norm_num) (power_bounds ho).2.2.2
  have hP : (2:ℝ) < p := by exact_mod_cast ho
  have hc : 0 < 1-(1/(p:ℝ))^2 := lt_of_lt_of_le (by norm_num) (power_bounds ho).2.2.1
  have hwp : (1-(1/(p:ℝ))^2)/baseWeight (1/(p:ℝ))=(p:ℝ)/(p-1) := by
    rw [baseWeight,div_mul_eq_div_div,div_self hc.ne']
    field_simp
  have hr : (1/(p:ℝ))^6/(1-(1/(p:ℝ))^2)=1/((p:ℝ)^6-(p:ℝ)^4) := by
    have hpos : 0 < (p:ℝ)^6-(p:ℝ)^4 := by
      rw [show (p:ℝ)^6-(p:ℝ)^4 = (p:ℝ)^4*((p:ℝ)^2-1) by ring]
      exact mul_pos (by positivity) (by nlinarith)
    field_simp
  have h : ∀ x : ℝ, baseWeight (1/(p:ℝ))*x / F = x / floorDensity N := by
    intro x
    unfold F
    rw [floorDensity_mul hp (by decide) (NeZero.pos _) cop,mul_div_mul_left _ _ hb.ne']
  rw [walk3_eq,walk3_eq,positive_lift (e:=6) hf hp (by decide) ho cop,hr,hwp]
  congr 1
  unfold signAvg pairAvg
  apply sum_congr rfl
  intro x _
  dsimp only
  rw [h,h,show ((6:ℕ):ℝ)+1 = 7 by norm_num,wide_value hP (by
    exact div_pos ((floor_bounds N).1.trans_le (density_floor N (NeZero.pos _) hn x)) (floor_bounds N).1)]

#print axioms FareyProfile.wide_value

end FareyProfile
#print axioms FareyProfile.six_lift


