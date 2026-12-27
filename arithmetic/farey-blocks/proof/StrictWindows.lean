import SweepDifference
import WindowLimits
import SparseDistance

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

def swapGap (T : ℕ) := walk3 (swapLeft T) - walk3 (swapRight T)

def swapScore (T : ℕ) := 2/floorDensity (swapBase T)

def retainedPair (T : ℕ) :=
  oddReduction (swapLeft T) = swapLeft T ∧ oddReduction (swapRight T) = swapRight T ∧
  1/36 < walk3 (swapLeft T) ∧ walk3 (swapLeft T) < 5/6 ∧
  1/36 < walk3 (swapRight T) ∧ walk3 (swapRight T) < 5/6

theorem swap_safe {T : ℕ} (ht : 0 < T) (hs : Squarefree T)
    (htail : ∀ p ∈ T.primeFactors, 11 < p)
    (hl : 19/2 < swapScore T) (hu : swapScore T < 12) : retainedPair T := by
  obtain ⟨hl',hr'⟩ := swap_retained ht hs htail hl
  obtain ⟨ha,hb⟩ := swap_distances ht htail hu
  obtain ⟨hc,hd⟩ := swap_lower ht htail
  exact ⟨hl',hr',hc,ha,hd,hb⟩

theorem gap_factor (T : ℕ) :
    0 < floorDensity (swapBase T)*(3/8) ∧ floorDensity (swapBase T)*(3/8) < 1 := by
  have h := (floor_bounds (swapBase T)).1
  have hu := (floor_bounds (swapBase T)).2.trans
    (Real.exp_le_one_iff.mpr (neg_nonpos.mpr (by unfold alpha; positivity)))
  constructor <;> linarith

theorem strict_before {T : ℕ} {δ : ℝ} (ht : 0 < T) (ho : Odd T) (hs : Squarefree T)
    (htail : ∀ p ∈ T.primeFactors, 11 < p)
    (hδ : 0 < δ) (hs' : δ < 1/100) (hb : beta T < δ/10000)
    (hl : δ ≤ swapRoot - swapScore T) (hu : swapRoot - swapScore T ≤ 2*δ) :
    retainedPair T ∧ 0 < swapGap T ∧ swapGap T < δ := by
  let : NeZero T := ⟨ht.ne'⟩
  have hlo : 19/2 < swapScore T := by unfold swapRoot at hu; linarith
  have hhi : swapScore T < 12 := by unfold swapRoot at hl; linarith
  have h := window_near_pos ho (fun p hp => (show 5 ≤ p by have := htail p hp; omega))
    _ (kernel_zero hhi.le) (fun t _ => kernel_diag _ t) hδ hs' hb hl hu
  obtain ⟨hc,hc'⟩ := gap_factor T
  refine ⟨swap_safe ht hs htail hlo hhi,?_⟩
  rw [swapGap,swap_difference ho htail hhi.le]
  exact ⟨mul_pos hc h.1, (mul_lt_of_lt_one_left h.1 hc').trans h.2⟩

theorem strict_after {T : ℕ} {δ : ℝ} (ht : 0 < T) (ho : Odd T) (hs : Squarefree T)
    (htail : ∀ p ∈ T.primeFactors, 11 < p)
    (hδ : 0 < δ) (hs' : δ < 1/100) (hb : beta T < δ/10000)
    (hl : δ ≤ swapScore T - swapRoot) (hu : swapScore T - swapRoot ≤ 2*δ) :
    retainedPair T ∧ -δ < swapGap T ∧ swapGap T < 0 := by
  let : NeZero T := ⟨ht.ne'⟩
  have hlo : 19/2 < swapScore T := by unfold swapRoot at hl; linarith
  have hhi : swapScore T < 12 := by unfold swapRoot at hu; linarith
  have h := window_near_neg ho (fun p hp => (show 5 ≤ p by have := htail p hp; omega))
    _ (kernel_zero hhi.le) (fun t _ => kernel_diag _ t) hδ hs' hb hl hu
  obtain ⟨hc,hc'⟩ := gap_factor T
  refine ⟨swap_safe ht hs htail hlo hhi,?_⟩
  rw [swapGap,swap_difference ho htail hhi.le]
  refine ⟨h.1.trans ?_,mul_neg_of_pos_of_neg hc h.2⟩
  simpa only [one_mul,swapScore] using mul_lt_mul_of_neg_right hc' h.2

end FareyProfile
#print axioms FareyProfile.swap_safe
#print axioms FareyProfile.gap_factor
#print axioms FareyProfile.strict_before
#print axioms FareyProfile.strict_after

