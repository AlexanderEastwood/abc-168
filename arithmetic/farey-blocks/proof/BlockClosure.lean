import BlockRange

/-! The exact closed range of the scaled differences, and an arithmetic
criterion for the existence of either strict sign. -/
noncomputable section
namespace FareyProfile
open Set

def observedGaps (R B : ℕ) := scaledGap R '' {S : ℕ | admissibleTail R S B}

theorem block_closure {R : ℕ} [NeZero R] (hor : Odd R) (sr : Squarefree R)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) (B : ℕ) (h : blockStart R < 12) :
    closure (observedGaps R B) =
      (fun z => blockKernel R z 1 1) '' Icc (blockStart R) 12 := by
  apply le_antisymm
  · refine closure_minimal ?_ (isCompact_Icc.image (block_line R)).isClosed
    rintro _ ⟨S,hs,rfl⟩
    change admissibleTail R S B at hs
    obtain ⟨z,hz,hzu,hg⟩ := block_sample hor pr hs
    have hscore : swapScore (R*S) < 12 := hs.2.2.2.2.2.2.2.2.2.2.1
    exact ⟨z,⟨hz,hzu.trans hscore.le⟩,hg.symm⟩
  rw [image_subset_iff,← closure_Ioo h.ne]
  refine closure_minimal ?_ (isClosed_closure.preimage (block_line R))
  intro z hz
  apply Metric.mem_closure_iff.mpr
  intro ε he
  obtain ⟨S,hs,_,hgap,_⟩ := block_dense hor sr pr B hz.1 hz.2 he
  refine ⟨scaledGap R S,⟨S,hs,rfl⟩,?_⟩
  rw [dist_comm,Real.dist_eq]
  exact hgap

theorem block_open_test {R : ℕ} [NeZero R] (hor : Odd R) (sr : Squarefree R)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) (B : ℕ) {U : Set ℝ} (hu : IsOpen U) :
    (∃ S : ℕ, admissibleTail R S B ∧ scaledGap R S ∈ U) ↔
      ∃ z : ℝ, blockStart R < z ∧ z < 12 ∧ blockKernel R z 1 1 ∈ U := by
  constructor
  · rintro ⟨S,hs,hg⟩
    obtain ⟨z,hz,hzu,he⟩ := block_sample hor pr hs
    have hscore : swapScore (R*S) < 12 := hs.2.2.2.2.2.2.2.2.2.2.1
    have h := hz.trans_lt (hzu.trans_lt hscore)
    by_contra! hn
    have hall : Icc (blockStart R) 12 ⊆ (fun z => blockKernel R z 1 1) ⁻¹' Uᶜ := by
      rw [← closure_Ioo h.ne]
      exact closure_minimal (fun t ht => hn t ht.1 ht.2)
        (hu.isClosed_compl.preimage (block_line R))
    rw [he] at hg
    exact hall (show z ∈ Icc _ _ from ⟨hz,hzu.trans hscore.le⟩) hg
  rintro ⟨z,hz,hzu,hg⟩
  obtain ⟨ε,he,hball⟩ := Metric.isOpen_iff.mp hu _ hg
  obtain ⟨S,hs,_,hgap,_⟩ := block_dense hor sr pr B hz hzu he
  refine ⟨S,hs,hball ?_⟩
  rwa [Metric.mem_ball,Real.dist_eq]

theorem negative_block_iff {R : ℕ} [NeZero R] (hor : Odd R) (sr : Squarefree R)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) (B : ℕ) :
    (∃ S : ℕ, admissibleTail R S B ∧ swapGap (R*S) < 0) ↔
      ∃ z : ℝ, blockStart R < z ∧ z < 12 ∧ blockKernel R z 1 1 < 0 := by
  refine Iff.trans ?_ (block_open_test hor sr pr B (isOpen_Iio (a:=(0:ℝ))))
  refine exists_congr fun S => and_congr_right fun hs => ?_
  exact (scaled_neg (fun q h => by have := hs.2.2.2.1 q h; omega)).symm

end FareyProfile
#print axioms FareyProfile.block_closure
#print axioms FareyProfile.block_open_test
#print axioms FareyProfile.negative_block_iff
