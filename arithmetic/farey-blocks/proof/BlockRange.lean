import BlockPoint
import BlockNear
import BlockSupport
import PrimeShift

noncomputable section
namespace FareyProfile
open Filter Topology Set
set_option maxHeartbeats 220000

def blockStart (R : ℕ) := max (swapScore R) (19/2)

def admissibleTail (R S B : ℕ) :=
  0 < S ∧ Odd S ∧ Squarefree S ∧ (∀ q ∈ S.primeFactors, max B 11 < q) ∧
  R.Coprime S ∧ regularSwap (R*S)

/-- Every scaled gap is a single value of the block profile in the feasible
score interval. That parameter need not itself be the score of an integer. -/
theorem block_sample {R S B : ℕ} [NeZero R] (hor : Odd R)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) (h : admissibleTail R S B) :
    ∃ y : ℝ, blockStart R ≤ y ∧ y ≤ swapScore (R*S) ∧
      scaledGap R S = blockKernel R y 1 1 := by
  obtain ⟨hs,hos,_,ps,hc,ht⟩ := h
  let : NeZero S := ⟨hs.ne'⟩
  have hs' : ∀ q ∈ S.primeFactors, 11 < q := fun _ hq => (le_max_right _ _).trans_lt (ps _ hq)
  have h5 : ∀ q ∈ S.primeFactors, 5 ≤ q := fun q hq => by have := hs' q hq; omega
  obtain ⟨_,he,_⟩ := block_score (NeZero.pos R) hs pr hs' hc
  have h₁ := ht.2.2.2.2.1
  have h₂ := ht.2.2.2.2.2.1
  let z := swapScore (R*S)
  have hz : 0 < z := lt_trans (by norm_num) h₁
  have hct : Continuous (fun t => blockKernel R z t t) := by
    have hh : Continuous (fun t : ℝ => (z,t)) := by fun_prop
    simpa only [Function.comp_def,Function.uncurry] using (block_continuous R).comp hh
  obtain ⟨t,ht₁,ht₂,hval⟩ :=
    sparse_point hos h5 (blockKernel R z) (block_no_marks hor h₂.le) hct
  have htp := zero_lt_one.trans_le ht₁
  have hlow : swapScore R ≤ z/t := by
    have h := (div_eq_iff (floor_bounds S).1.ne').mp he.symm
    change swapScore R = z * floorDensity S at h
    rw [h,le_div_iff₀ htp,mul_assoc,mul_comm (floorDensity S)]
    exact mul_le_of_le_one_right hz.le ht₂
  have hhi : z/t ≤ z := div_le_self hz.le ht₁
  have hv : scaledGap R S = blockKernel R (z/t) 1 1 := by
    refine (scaled_gap_eq hc ht).trans (hval.trans ?_)
    rw [block_scale R z ht₁,mul_div_cancel_left₀ _ htp.ne']
  refine ⟨max (z/t) (19/2),max_le_max_right _ hlow,max_le hhi h₁.le,hv.trans ?_⟩
  rcases le_total (19/2) (z/t) with h|h
  · rw [max_eq_left h]
  rw [max_eq_right h,block_zero hor h,block_zero hor le_rfl]

/-- Conversely, approximate any interior score and its profile value at
once, with every new prime above a prescribed cutoff. -/
theorem block_dense {R : ℕ} [NeZero R] (hor : Odd R) (sr : Squarefree R)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) (B : ℕ) {z ε : ℝ}
    (hl : blockStart R < z) (hu : z < 12) (he : 0 < ε) :
    ∃ S : ℕ, admissibleTail R S B ∧ |swapScore (R*S)-z| < ε ∧
      |scaledGap R S - blockKernel R z 1 1| < ε ∧ swapScore (R*S) < z ∧
      (19/2 < floorDensity R * z → regularSwap S ∧
        (floorDensity R * z ≤ swapRoot → 0 < swapGap S)) := by
  obtain ⟨δ,hd,hn⟩ := block_near hor hu he
  obtain ⟨hrz,hlo⟩ := max_lt_iff.mp hl
  obtain ⟨S,hs,hos,ss,ps,hb,hc,ht,ha,hz,hpre,hrs⟩ :=
    block_approach (NeZero.pos R) hor sr pr B hrz hlo hu (lt_min hd he)
  have hs' : ∀ q ∈ S.primeFactors, 11 < q := fun _ hq => (le_max_right _ _).trans_lt (ps _ hq)
  have h5 : ∀ q ∈ S.primeFactors, 5 ≤ q := fun q hq => by have := hs' q hq; omega
  refine ⟨S,⟨hs,hos,ss,ps,hc,ht⟩,(lt_min_iff.mp ha).2,
    hn S hs hos h5 hc ht (lt_min_iff.mp hb).1 (lt_min_iff.mp ha).1,hz,?_⟩
  intro hw
  refine ⟨hrs hw,?_⟩
  intro hroot
  apply before_sign hs hos hs' (hrs hw).2.2.2.2.1
  rw [hpre]
  exact (mul_lt_mul_of_pos_left hz (floor_bounds R).1).trans_le hroot

end FareyProfile
#print axioms FareyProfile.block_sample
#print axioms FareyProfile.block_dense
