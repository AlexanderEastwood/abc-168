import SparseOrder
import SweepDifference

/-! A negative folded value at unit scale persists in an open interval
for every admissible odd tail whose squared reciprocal sum is small. -/
noncomputable section
namespace FareyProfile
open Filter Topology

private theorem diagonal_upper {z t : ℝ} (hz : z ≤ 12) (ht : 1 ≤ t) :
    swapKernel z t t ≤ 1 := by
  rw [kernel_diag]
  have ht7 (x : ℝ) (hx : 1 ≤ x) : swapTent 7 z x ≤ 12 := by
    apply max_le (by norm_num)
    apply min_le_of_left_le
    norm_num
    linarith
  have hu := ht7 t ht
  have hv := ht7 (11/(11-1)*t) (by norm_num; linarith)
  have hw : 0 ≤ swapTent 11 z t := le_max_left _ _
  have hx : 0 ≤ swapTent 11 z (7/(7-1)*t) := le_max_left _ _
  unfold swapArm
  norm_num at hv hx ⊢
  linarith only [hu,hv,hw,hx]

private theorem folded_continuous (p : ℕ) :
    Continuous (Function.uncurry (fun z t => foldPrime p (swapKernel z) t t)) := by
  simp only [foldPrime,kernel_diag,swapArm,swapTent]
  fun_prop

theorem folded_negative {p : ℕ} (hp : 19 ≤ p) {z₀ : ℝ} (hz : z₀ < 12)
    (hneg : foldPrime p (swapKernel z₀) 1 1 < 0) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ᶠ z in 𝓝 z₀, ∀ T : ℕ, ∀ [NeZero T],
      Odd T → (∀ q ∈ T.primeFactors, 5 ≤ q) → beta T < ε →
        signAvg T (foldPrime p (swapKernel z)) < 0 := by
  have h5 : 5 ≤ p := by omega
  obtain ⟨hu,hv,hw⟩ := sparse_weights h5
  have hz' : ∀ᶠ z in 𝓝 z₀, z < 12 := gt_mem_nhds hz
  let K : ℝ → ℝ → ℝ := fun z t => foldPrime p (swapKernel z) t t
  have hbound : ∀ᶠ z in 𝓝 z₀, ∀ t : ℝ, 1 ≤ t → K z t ≤ unitMass p + flatMass p := by
    filter_upwards [hz'] with z h
    intro t ht
    exact add_le_add (mul_le_of_le_one_right hu.le (diagonal_upper h.le ht))
      (mul_le_of_le_one_right hv.le (diagonal_upper h.le (one_le_mul_of_one_le_of_one_le hw ht)))
  obtain ⟨A,B,hA,hAB,hline⟩ :=
    local_affine_upper (K:=K) (folded_continuous p).continuousAt hneg hbound
  have hB : 0 < B := hA.trans hAB
  refine ⟨(B-A)/(2*B),div_pos (sub_pos.mpr hAB) (by positivity),?_⟩
  filter_upwards [hz',hline] with z hzu hd
  intro T _ ho ht hb
  have hgap : A < B*(1-2*beta T) := by
    rw [lt_div_iff₀ (by positivity : 0 < 2*B)] at hb
    linarith only [hb]
  exact sign_negative ho ht _ (fold_no_marks h5 (kernel_zero hzu.le)) hB hgap hd

end FareyProfile
#print axioms FareyProfile.folded_negative
