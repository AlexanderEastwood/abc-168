import BlockClosure
import BlockRatio

noncomputable section
namespace FareyProfile
open Set Filter Topology

def blockReversal (R B : ℕ) :=
  ∃ S : ℕ, admissibleTail R S B ∧ regularSwap S ∧
    0 < swapGap S ∧ swapGap (R*S) < 0

theorem reverse_at {R : ℕ} [NeZero R] (hor : Odd R) (sr : Squarefree R)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) (B : ℕ) {z : ℝ}
    (hl : blockStart R < z) (hu : z < 12) (hn : blockKernel R z 1 1 < 0)
    (hpre : 19/2 < floorDensity R*z) (hroot : floorDensity R*z ≤ swapRoot) :
    blockReversal R B := by
  obtain ⟨S,hs,_,hgap,_,h⟩ := block_dense hor sr pr B hl hu (neg_pos.mpr hn)
  obtain ⟨hr,hpos⟩ := h hpre
  have h5 : ∀ p ∈ S.primeFactors, 5 ≤ p := fun p hp => by have := hs.2.2.2.1 p hp; omega
  refine ⟨S,hs,hr,hpos hroot,(scaled_neg h5).mp ?_⟩
  linarith only [(abs_lt.mp hgap).2]

theorem score_const {R : ℕ} [NeZero R] (pr : ∀ q ∈ R.primeFactors, 11 < q) :
    floorDensity R * swapScore R = 456533/102400 := by
  rw [swapScore,swap_floor (NeZero.pos R) pr]
  have hf := (floor_bounds R).1
  norm_num [baseWeight]
  field_simp
  norm_num

theorem block_feasible {R : ℕ} [NeZero R] (pr : ∀ q ∈ R.primeFactors, 11 < q)
    {z : ℝ} (hz : 19/2 < floorDensity R*z) (hf : floorDensity R ≤ 1) :
    blockStart R < z := by
  have h0 := (floor_bounds R).1
  have hp := pos_of_mul_pos_right (lt_trans (by norm_num) hz) h0.le
  apply max_lt
  · apply lt_of_mul_lt_mul_left _ h0.le
    rw [score_const pr]
    exact lt_trans (by norm_num) hz
  exact hz.trans_le (mul_le_of_le_one_left hp.le hf)

theorem reverse_necessary {R : ℕ} [NeZero R] (pr : ∀ q ∈ R.primeFactors, 11 < q)
    {B : ℕ} (hr : blockReversal R B) : 19/24 < floorDensity R := by
  obtain ⟨S,⟨hs,_,_,ps,hc,ht⟩,rs,_,_⟩ := hr
  have hs' : ∀ q ∈ S.primeFactors, 11 < q := fun _ hq => (le_max_right _ _).trans_lt (ps _ hq)
  have h := (block_score (NeZero.pos R) hs pr hs' hc).2.2
  have h1 := rs.2.2.2.2.1
  have h2 := mul_lt_mul_of_pos_left ht.2.2.2.2.2.1 (floor_bounds R).1
  linarith only [h,h1,h2]

theorem endpoint_suffices {R : ℕ} [NeZero R] (hor : Odd R) (sr : Squarefree R)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) (B : ℕ)
    (h : blockStart R < 12) (hn : blockKernel R 12 1 1 < 0) :
    ∃ S : ℕ, admissibleTail R S B ∧ swapGap (R*S) < 0 := by
  apply (negative_block_iff hor sr pr B).mpr
  have hg : ∀ᶠ x in 𝓝[<] (12:ℝ), blockKernel R x 1 1 < 0 :=
    ((block_line R).continuousAt.eventually (gt_mem_nhds hn)).filter_mono nhdsWithin_le_nhds
  have hh : ∀ᶠ x in 𝓝[<] (12:ℝ), blockStart R < x :=
    (eventually_gt_nhds h).filter_mono nhdsWithin_le_nhds
  have hx : ∀ᶠ x in 𝓝[<] (12:ℝ), x < 12 := self_mem_nhdsWithin
  exact (hh.and (hx.and hg)).exists

end FareyProfile
#print axioms FareyProfile.reverse_at
#print axioms FareyProfile.score_const
#print axioms FareyProfile.block_feasible
#print axioms FareyProfile.reverse_necessary
#print axioms FareyProfile.endpoint_suffices
