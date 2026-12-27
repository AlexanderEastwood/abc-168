import BlockTarget
import BlockAffine

noncomputable section
namespace FareyProfile
open Filter Topology

theorem reverse_large_floor {R : ℕ} [NeZero R] (hr : 1 < R) (hor : Odd R) (sr : Squarefree R)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) (B : ℕ) (hb : swapRoot ≤ floorDensity R * 12) :
    blockReversal R B := by
  have hp : 0 < swapRoot := by norm_num [swapRoot]
  let b := floorDensity R
  have hf : 0 < b := (floor_bounds R).1
  have hlt : b < 1 := block_floor_lt hr
  have hl : swapRoot < swapRoot/b := (lt_div_iff₀ hf).mpr
    (mul_lt_of_lt_one_right hp hlt)
  have hu : swapRoot/b ≤ 12 := (div_le_iff₀ hf).mpr (by rw [mul_comm]; exact hb)
  let z := (8*swapRoot + swapRoot/b)/9
  have hz : z ≤ 176/15 := by
    unfold z
    unfold swapRoot at *
    linarith only [hu]
  have hz' : b*z = (8*swapRoot*b + swapRoot)/9 := by
    unfold z
    field_simp
  have hlow : 56/5 ≤ b*z := by
    rw [hz']
    change swapRoot ≤ b * 12 at hb
    norm_num [swapRoot] at hb ⊢
    linarith
  have hpre : b*z ≤ swapRoot := by
    rw [hz']
    linarith only [mul_lt_of_lt_one_right hp hlt]
  have hd := diagMass_pos (n:=R) fun p h => by have := pr p h; omega
  have he : swapRoot * (1 + (1 / b - 1) / 10) = (9*swapRoot + swapRoot/b)/10 := by ring
  have hv : swapRoot * (diagMoment R / diagMass R) < z := by
    refine lt_of_le_of_lt (mul_le_mul_of_nonneg_left
      (block_ratio (NeZero.pos R) hor pr) hp.le) ?_
    change swapRoot * (1 + (1 / b - 1) / 10) < z
    rw [he]
    unfold z
    linarith only [hl]
  rw [← mul_div_assoc,div_lt_iff₀ hd] at hv
  have hne : blockKernel R z 1 1 < 0 := by
    rw [block_affine hor pr hlow hz]
    exact mul_neg_of_pos_of_neg swap_slope_pos (sub_neg.mpr hv)
  have hw : 19/2 < b*z := lt_of_lt_of_le (by norm_num) hlow
  exact reverse_at hor sr pr B (block_feasible pr hw hlt.le)
    (hz.trans_lt (by norm_num)) hne hw hpre

theorem reverse_endpoint {R : ℕ} [NeZero R] (hr : 1 < R) (hor : Odd R) (sr : Squarefree R)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) (B : ℕ)
    (hf : 19/24 < floorDensity R) (hn : blockKernel R 12 1 1 < 0) :
    blockReversal R B := by
  rcases le_total swapRoot (floorDensity R*12) with h|h
  · exact reverse_large_floor hr hor sr pr B h
  have hg : ∀ᶠ x in 𝓝[<] (12:ℝ), blockKernel R x 1 1 < 0 :=
    ((block_line R).continuousAt.eventually (gt_mem_nhds hn)).filter_mono nhdsWithin_le_nhds
  have hc : Continuous (fun x => floorDensity R*x) := by fun_prop
  have hh : ∀ᶠ x in 𝓝[<] (12:ℝ), 19/2 < floorDensity R*x :=
    (hc.continuousAt.eventually (lt_mem_nhds
      (show 19/2 < floorDensity R*12 by linarith))).filter_mono nhdsWithin_le_nhds
  have hx : ∀ᶠ x in 𝓝[<] (12:ℝ), x < 12 := self_mem_nhdsWithin
  obtain ⟨z,hw,hz,hneg⟩ := (hh.and (hx.and hg)).exists
  exact reverse_at hor sr pr B (block_feasible pr hw (block_floor_lt hr).le) hz hneg hw
    ((mul_le_mul_of_nonneg_left hz.le (floor_bounds R).1.le).trans h)

/-- The only hypothesis here beyond the arithmetic conditions is the
endpoint implication. The general proof of that implication uses an
external rational certificate and is not asserted by this declaration. -/
theorem reverse_given_endpoint_rule {R : ℕ} [NeZero R] (hr : 1 < R)
    (hor : Odd R) (sr : Squarefree R) (pr : ∀ q ∈ R.primeFactors, 11 < q) (B : ℕ)
    (rule : ∀ z : ℝ, blockStart R < z → z < 12 → blockKernel R z 1 1 < 0 →
      blockKernel R 12 1 1 < 0) :
    blockReversal R B ↔ 19/24 < floorDensity R ∧ blockKernel R 12 1 1 < 0 := by
  constructor
  · intro h
    refine ⟨reverse_necessary pr h,?_⟩
    obtain ⟨S,hs,_,_,hg⟩ := h
    obtain ⟨z,hl,hu,hn⟩ := (negative_block_iff hor sr pr B).mp ⟨S,hs,hg⟩
    exact rule z hl hu hn
  exact fun h => reverse_endpoint hr hor sr pr B h.1 h.2

end FareyProfile
#print axioms FareyProfile.reverse_large_floor
#print axioms FareyProfile.reverse_endpoint
#print axioms FareyProfile.reverse_given_endpoint_rule
