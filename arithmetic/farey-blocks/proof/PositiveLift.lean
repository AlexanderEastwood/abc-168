import PowerGap

/-! Normalize the exact signed lift using three positive parts.
F is typically the product of base weights over the full prime set.
Choosing any positive F amounts to rescaling the two likelihoods. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

def callGap (r L w z X Y : ℝ) :=
  (1-r)*max 0 (z-L*X-Y) + r*max 0 (z-(L+w)*X-Y) - max 0 (z-(L+r*w)*X-Y)

theorem clip_positive (r l h t : ℝ) :
    clipGap r l h t = (1-r)*max 0 (t-l) + r*max 0 (t-h) -
      max 0 (t-((1-r)*l+r*h)) := by
  have aux (x : ℝ) : min t x = t-max 0 (t-x) := by
    rcases le_total t x with ht|ht
    · rw [min_eq_left ht,max_eq_left (sub_nonpos.mpr ht),sub_zero]
    rw [min_eq_right ht,max_eq_right (sub_nonneg.mpr ht)]
    ring
  rw [clipGap,aux,aux,aux]
  ring

theorem clip_scale {F b : ℝ} (hf : 0 < F) (hb : 0 < b) (r L c x y : ℝ) :
    clipGap r (L*b*x) ((L*b+c)*x) (2-b*y) =
    F*callGap r L (c/b) (2/F) (b*x/F) (b*y/F) := by
  have aux (s : ℝ) :
      F * max 0 (2/F - s*(b*x/F) - b*y/F) = max 0 (2-s*b*x-b*y) := by
    rw [mul_max_of_nonneg _ _ hf.le,mul_zero]
    congr 1
    field_simp
  rw [clip_positive,callGap,mul_sub,mul_add,mul_left_comm F (1-r),
    mul_left_comm F r,aux,aux,aux]
  have e : (L+c/b)*b = L*b+c := by field_simp
  have f : (L+r*(c/b))*b*x = (1-r)*(L*b*x)+r*((L*b+c)*x) := by field_simp; ring
  rw [e,f,sub_right_comm 2 (b*y) (L*b*x),sub_right_comm 2 (b*y) ((L*b+c)*x),
    sub_right_comm 2 (b*y)]

theorem positive_lift {p e N : ℕ} [NeZero p] [NeZero N] {F : ℝ} (hf : 0 < F)
    (hp : p.Prime) (he : 0 < e) (ho : 2 < p) (cop : p.Coprime N) :
    let r := 1/(p:ℝ)
    let b := baseWeight r
    let c := 1-r^2
    distance (p^(e+1)*N) 3 - distance (p^e*N) 3 =
      F*(r^e/c) * pairAvg N (fun x y =>
        callGap r ((e:ℝ)+1) (c/b) (2/F) (b*x/F) (b*y/F)) := by
  intro r b c
  have hb : 0 < b := lt_of_lt_of_le (by norm_num) (power_bounds ho).2.2.2
  rw [power_gap hp he ho cop]
  rw [pairAvg,pairAvg,mul_sum,mul_sum]
  apply sum_congr rfl
  intro x _
  rw [clip_scale hf hb]
  dsimp only [r,b,c]
  ring

end FareyProfile
#print axioms FareyProfile.clip_positive
#print axioms FareyProfile.clip_scale
#print axioms FareyProfile.positive_lift
