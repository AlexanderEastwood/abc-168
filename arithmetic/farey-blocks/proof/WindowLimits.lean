import WindowApprox
import SparseTransfer

/-!
Strict inequalities of either sign with arbitrarily small magnitude near
the rational crossing. Subtract a small bounded test supported entirely
below the mark threshold to control the magnitude without losing noMarks.
-/
noncomputable section
namespace FareyProfile
open Finset

variable {n : ℕ} [NeZero n] {z δ : ℝ}

private theorem window_affine (ho : Odd n) (ht : ∀ p ∈ n.primeFactors, 5 ≤ p)
    (G : ℝ → ℝ → ℝ) (hf : noMarks G)
    (hδ : 0 < δ) (hs : δ < 1/100) (hb : beta n < δ/10000)
    (hd : ∀ t : ℝ, 1 ≤ t → G t t ≤ (t-1)/10000-δ/20000000) :
    signAvg n G < 0 := by
  refine sign_negative ho ht G hf (A := 1/10000) (B := 1/10000+δ/20000000)
    (by positivity) ?_ ?_
  · have hb' : beta n < 1/1000000 := by linarith only [hs,hb]
    linarith only [hδ,hb,mul_lt_mul_of_pos_left hb' hδ]
  · intro t h
    linarith only [hd t h]

private theorem window_small (ho : Odd n) (ht : ∀ p ∈ n.primeFactors, 5 ≤ p)
    (G : ℝ → ℝ → ℝ) (hf : noMarks G)
    (hδ : 0 < δ) (hs : δ < 1/100) (hb : beta n < δ/10000)
    (hd : ∀ t : ℝ, 1 ≤ t → δ/20000000-(t-1)/10000 ≤ G t t ∧
      G t t ≤ (t-1)/10000+δ/2) :
    0 < signAvg n G ∧ signAvg n G < δ := by
  constructor
  · have hn : signAvg n (fun x y => (-1)*G x y) < 0 := by
      apply window_affine ho ht _ _ hδ hs hb
      · intro t h
        linarith only [(hd t h).1]
      · intro x y h
        simp [hf x y h]
    rw [← sign_smul] at hn
    linarith only [hn]
  let J := fun x y : ℝ => if x < 2 ∧ y < 2 then δ else 0
  have hJ : noMarks J := by
    intro x y h
    unfold J
    exact ite_eq_right (by rcases h with h|h <;> intro he <;> linarith)
  have hle : signAvg n J ≤ δ := by
    unfold signAvg pairAvg
    refine le_trans (b := ∑ _ : FareyMoment.Digits.Primitive n, uniformWeight n * δ) ?_ ?_
    · refine sum_le_sum fun i _ => mul_le_mul_of_nonneg_left ?_
        (show 0 ≤ uniformWeight n by unfold uniformWeight; positivity)
      dsimp only [J]
      split
      · exact le_rfl
      · exact hδ.le
    · rw [← sum_mul,stat_sum,one_mul]
  have he : signAvg n G - signAvg n J < 0 := by
    rw [sign_sub]
    refine window_affine ho ht _ ?_ hδ hs hb ?_
    · intro x y h
      simp only [hf x y h,hJ x y h,sub_zero]
    intro t h
    by_cases h2 : t < 2
    · rw [show J t t = δ from ite_eq_left ⟨h2,h2⟩]
      linarith only [hδ,(hd t h).2]
    · have hc : 2 ≤ t := le_of_not_gt h2
      have hmark : 2 ≤ t ∧ 1 ≤ t ∨ 2 ≤ t ∧ 1 ≤ t := Or.inl ⟨hc,h⟩
      rw [hf t t hmark,hJ t t hmark]
      linarith only [hs,hc]
  exact (sub_neg.mp he).trans_le hle

theorem window_near_pos (ho : Odd n) (ht : ∀ p ∈ n.primeFactors, 5 ≤ p)
    (H : ℝ → ℝ → ℝ) (hf : noMarks H)
    (hd : ∀ t : ℝ, 1 ≤ t → H t t = swapArm 7 11 z t - swapArm 11 7 z t)
    (hδ : 0 < δ) (hs : δ < 1/100) (hb : beta n < δ/10000)
    (hl : δ ≤ swapRoot - z) (hu : swapRoot - z ≤ 2*δ) :
    0 < signAvg n H ∧ signAvg n H < δ := by
  unfold swapRoot at hl hu
  have hl' : 58/5 ≤ z := by linarith only [hu,hs]
  have hu' : z ≤ 293/25 := by linarith only [hl,hδ]
  refine window_small ho ht H hf hδ hs hb ?_
  intro t h
  rw [hd t h]
  have hw := abs_le.mp (swap_arm_approx hl' hu' h)
  unfold swapSlope swapRoot at hw
  constructor <;> linarith only [hl,hu,hw,hδ]

theorem window_near_neg (ho : Odd n) (ht : ∀ p ∈ n.primeFactors, 5 ≤ p)
    (H : ℝ → ℝ → ℝ) (hf : noMarks H)
    (hd : ∀ t : ℝ, 1 ≤ t → H t t = swapArm 7 11 z t - swapArm 11 7 z t)
    (hδ : 0 < δ) (hs : δ < 1/100) (hb : beta n < δ/10000)
    (hl : δ ≤ z - swapRoot) (hu : z - swapRoot ≤ 2*δ) :
    -δ < signAvg n H ∧ signAvg n H < 0 := by
  unfold swapRoot at hl hu
  have hl' : 58/5 ≤ z := by linarith only [hl,hδ]
  have hu' : z ≤ 293/25 := by linarith only [hu,hs]
  have hw : 0 < signAvg n (fun x y => (-1)*H x y) ∧
      signAvg n (fun x y => (-1)*H x y) < δ := by
    refine window_small ho ht _ ?_ hδ hs hb ?_
    · intro x y h
      simp [hf x y h]
    intro t h
    rw [hd t h]
    have ha := abs_le.mp (swap_arm_approx hl' hu' h)
    unfold swapSlope swapRoot at ha
    constructor <;> linarith only [hl,hu,ha,hδ]
  rw [← sign_smul] at hw
  constructor <;> linarith only [hw]

end FareyProfile
#print axioms FareyProfile.window_near_pos
#print axioms FareyProfile.window_near_neg
