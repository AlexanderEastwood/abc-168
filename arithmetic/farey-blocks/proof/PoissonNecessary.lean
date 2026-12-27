import PoissonLimitTail

/-! Necessity of the diverging reciprocal-prime sum. Each flag is
at least one, so the overlap retains mass at least exp(-a). -/
noncomputable section
namespace FareyProfile
open Real Filter Topology

theorem phi_overlap {a : ℝ} (ha : 0 ≤ a) : exp (-a) ≤ 1 - phi a := by
  let g := fun z : ℕ × ℕ => joint a z * min 1 (exp (-a) * flag z.1 z.2)
  have hsum : Summable g := (joint_one ha).summable.of_nonneg_of_le
    (fun z => mul_nonneg (joint_nn ha z) (le_min zero_le_one (by unfold flag; positivity)))
    (fun z => mul_le_of_le_one_right (joint_nn ha z) (min_le_left _ _))
  have h := (joint_one ha).mul_right (exp (-a))
  rw [one_mul] at h
  rw [phi,sub_sub_cancel]
  calc
    _ = ∑' z, joint a z * exp (-a) := h.tsum_eq.symm
    _ ≤ ∑' z, g z := by
      refine h.summable.tsum_le_tsum (fun z => ?_) hsum
      refine mul_le_mul_of_nonneg_left (le_min (exp_le_one_iff.mpr (by linarith))
        (le_mul_of_one_le_right (exp_pos _).le ?_)) (joint_nn ha z)
      unfold flag
      linarith [one_le_pow₀ (by norm_num : (1:ℝ) ≤ 2) (n:=z.1),
        one_le_pow₀ (by norm_num : (1:ℝ) ≤ 2) (n:=z.2)]

theorem three_necessary {n : ℕ → ℕ} {d : ℕ → ℝ}
    (hd : Tendsto d atTop (𝓝 1))
    (hb : Tendsto (fun i => beta (n i)) atTop (𝓝 0))
    (h : ∀ i, |d i - phi (alpha (n i))| ≤ 7 * beta (n i)) :
    Tendsto (fun i => alpha (n i)) atTop atTop := by
  have he : Tendsto (fun i => 1 - d i + 7 * beta (n i)) atTop (𝓝 0) := by
    simpa only [sub_self,mul_zero,zero_add] using
      (tendsto_const_nhds (x:=(1:ℝ)) |>.sub hd).add (hb.const_mul 7)
  apply tendsto_atTop.mpr
  intro k
  filter_upwards [he.eventually_lt_const (exp_pos (-k))] with i hi
  have ha : 0 ≤ alpha (n i) := Finset.sum_nonneg (fun _ _ => by positivity)
  have hle := (abs_le.mp (h i)).2
  have hlt : exp (-alpha (n i)) < exp (-k) := by
    linarith only [phi_overlap ha, hi, hle]
  exact (neg_lt_neg_iff.mp (exp_lt_exp.mp hlt)).le

end FareyProfile
#print axioms FareyProfile.phi_overlap
#print axioms FareyProfile.three_necessary
