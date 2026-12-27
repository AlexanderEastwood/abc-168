import BlockStability
import BlockApproach

noncomputable section
namespace FareyProfile
open Filter Topology

/-- Scale the difference of true distances by the positive common factor
and the first moment of the additional primes. -/
def scaledGap (R S : ℕ) :=
  swapGap (R*S) / (floorDensity (swapBase (R*S))*(3/8)) / diagMoment S

theorem scaled_gap_eq {R S : ℕ} [NeZero R] [NeZero S] (hc : R.Coprime S)
    (hr : regularSwap (R*S)) :
    scaledGap R S =
      signAvg S (blockKernel R (swapScore (R*S))) / diagMoment S := by
  obtain ⟨_,ho,_,pt,_,hu,_⟩ := hr
  rw [scaledGap,swapGap,swap_difference ho pt hu.le,block_crt hc,
    mul_div_cancel_left₀ _ (gap_factor (R*S)).1.ne']
  rfl

theorem scaled_neg {R S : ℕ} (ps : ∀ p ∈ S.primeFactors, 5 ≤ p) :
    scaledGap R S < 0 ↔ swapGap (R*S) < 0 := by
  rw [scaledGap,div_lt_iff₀ (diagMoment_pos ps),zero_mul,
    div_lt_iff₀ (gap_factor (R*S)).1,zero_mul]

theorem block_near {R : ℕ} [NeZero R] (hor : Odd R) {z ε : ℝ} (hz : z < 12)
    (he : 0 < ε) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ S : ℕ, 0 < S → Odd S → (∀ q ∈ S.primeFactors, 5 ≤ q) →
      R.Coprime S → regularSwap (R*S) → beta S < δ → |swapScore (R*S)-z| < δ →
      |scaledGap R S - blockKernel R z 1 1| < ε := by
  let H := fun y x t => -blockKernel R y x t
  have hcont : Continuous (Function.uncurry (fun y t => H y t t)) := (block_continuous R).neg
  have hfm : ∀ y, y ≤ 12 → noMarks (H y) := by
    intro y hy x t h
    simp only [H, block_no_marks hor hy x t h, neg_zero]
  have hbd : ∀ y, y ≤ 12 → ∀ t, 1 ≤ t → H y t t ≤ 1 := by
    intro y hy t ht
    exact neg_le.mp (block_lower hor hy ht)
  obtain ⟨u,hu,hup⟩ := stable_cut (K:=blockKernel R) (C:=blockKernel R z 1 1+ε)
    hz (block_continuous R) (fun y hy => block_no_marks hor hy)
    (fun _ hy _ ht => block_upper hor hy ht) (by linarith)
  obtain ⟨v,hv,hlo⟩ := stable_cut (K:=H) (C:=-blockKernel R z 1 1+ε)
    hz hcont hfm hbd (by unfold H; linarith)
  obtain ⟨d,hd,hboth⟩ := Metric.eventually_nhds_iff.mp (hup.and hlo)
  refine ⟨min d (min u v), lt_min hd (lt_min hu hv),?_⟩
  intro S hs ho ps hc hr hb ha
  let : NeZero S := ⟨hs.ne'⟩
  rw [scaled_gap_eq hc hr]
  have hb' := lt_min_iff.mp (lt_min_iff.mp hb).2
  obtain ⟨h₁,h₂⟩ := hboth (y:=swapScore (R*S)) (by rw [Real.dist_eq]; exact (lt_min_iff.mp ha).1)
  have h₃ := h₁ S ho ps hb'.1
  have h₄ := h₂ S ho ps hb'.2
  have eh (y : ℝ) : signAvg S (H y) = -signAvg S (blockKernel R y) := by
    simpa only [neg_one_mul,H] using (sign_smul S (-1) (blockKernel R y)).symm
  rw [eh,neg_div] at h₄
  rw [abs_lt]
  constructor <;> linarith only [h₃,h₄]

end FareyProfile
#print axioms FareyProfile.scaled_gap_eq
#print axioms FareyProfile.scaled_neg
#print axioms FareyProfile.block_near
