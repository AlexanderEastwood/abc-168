import BlockKernel
import BlockMoment

noncomputable section
namespace FareyProfile
open Filter Topology

/-- The conditional expectation normalized by the first moment
obeys every strict cut at the unit argument in a small neighborhood. -/
theorem stable_cut {K : ℝ → ℝ → ℝ → ℝ} {z₀ C : ℝ} (hz : z₀ < 12)
    (hc : Continuous (Function.uncurry (fun z t => K z t t)))
    (hf : ∀ z, z ≤ 12 → noMarks (K z))
    (hb : ∀ z, z ≤ 12 → ∀ t, 1 ≤ t → K z t t ≤ 1)
    (hc₀ : K z₀ 1 1 < C) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ᶠ z in 𝓝 z₀, ∀ S : ℕ, ∀ [NeZero S], Odd S →
      (∀ q ∈ S.primeFactors, 5 ≤ q) → beta S < ε →
      signAvg S (K z) / diagMoment S < C := by
  let L := fun z t => K z t t - C
  have hl : Continuous (Function.uncurry L) := hc.sub continuous_const
  have hneg : L z₀ 1 < 0 := sub_neg.mpr hc₀
  have hz' : ∀ᶠ z in 𝓝 z₀, z < 12 := gt_mem_nhds hz
  have hu : ∀ᶠ z in 𝓝 z₀, ∀ t : ℝ, 1 ≤ t → L z t ≤ 1-C := by
    filter_upwards [hz'] with z h
    exact fun t ht => sub_le_sub (hb z h.le t ht) (le_refl C)
  obtain ⟨A,B,hA,hAB,hline⟩ := local_affine_upper hl.continuousAt hneg hu
  have hB : 0 < B + |C| := add_pos_of_pos_of_nonneg (hA.trans hAB) (abs_nonneg _)
  refine ⟨(B-A)/(2*(B+|C|)),div_pos (sub_pos.mpr hAB) (by positivity),?_⟩
  filter_upwards [hz',hline] with z hzu hd
  intro S _ ho ht hβ
  have hgap : A+|C| < (B+|C|)*(1-2*beta S) := by
    rw [lt_div_iff₀ (by positivity : 0 < 2*(B+|C|))] at hβ
    linarith only [hβ]
  apply (div_lt_iff₀ (diagMoment_pos ht)).mpr
  apply sign_cut ho ht _ (hf z hzu.le) hB hgap
  intro t h
  have he := hd t h
  unfold L at he
  linarith only [he,mul_nonneg (neg_le_iff_add_nonneg.mp (neg_le_abs C)) (sub_nonneg.mpr h)]

end FareyProfile
#print axioms FareyProfile.stable_cut
