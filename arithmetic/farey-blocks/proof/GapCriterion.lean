import GapGlue
/-!
Strictness of a clipped gap for a primitive-column tail. The test is
division-free and remains valid when an oriented density is zero.
-/
noncomputable section
namespace FareyProfile
open FareyMoment.Digits Finset

private theorem clipGap_scale {r L H x : ℝ} (hr : 0 < r) (hr' : r < 1)
    (hlh : L < H) (hx : 0 ≤ x) (t : ℝ) :
    0 ≤ clipGap r (L*x) (H*x) t ∧
    (0 < clipGap r (L*x) (H*x) t ↔ L*x < t ∧ t < H*x) := by
  rcases hx.eq_or_lt with h|h
  · have hz : clipGap r (L*x) (H*x) t = 0 := by
      simp only [← h,clipGap,mul_zero,add_zero]
      ring
    rw [hz, ← h,mul_zero,mul_zero]
    exact ⟨le_rfl,⟨fun h => (lt_irrefl _ h).elim,fun h => h.1.trans h.2⟩⟩
  have hl := mul_lt_mul_of_pos_right hlh h
  refine ⟨?_,clipGap_positive_iff hr hr' hl t⟩
  rw [clipGap_tent hr hr' hl]
  exact le_max_left _ _

private theorem weight_pos (N : ℕ) [NeZero N] : 0 < uniformWeight N := by
  have : Nonempty (Primitive N) := ⟨wordColumn ![0,0,0]⟩
  unfold uniformWeight
  positivity

theorem pairGap_nonneg (N : ℕ) [NeZero N] {r b L H : ℝ}
    (hr : 0 < r) (hr' : r < 1) (hlh : L < H) :
    0 ≤ pairAvg N (fun x y => clipGap r (L*x) (H*x) (2-b*y)) := by
  refine sum_nonneg fun z _ => mul_nonneg (weight_pos N).le ?_
  exact (clipGap_scale hr hr' hlh (show 0 ≤ countDensity z by unfold countDensity; positivity) _).1

theorem pairGap_pos_iff (N : ℕ) [NeZero N] {r b L H : ℝ}
    (hr : 0 < r) (hr' : r < 1) (hlh : L < H) :
    0 < pairAvg N (fun x y => clipGap r (L*x) (H*x) (2-b*y)) ↔
      ∃ z : Primitive N, L * countDensity z < 2 - b * countDensity (primitiveNeg z) ∧
      2 - b * countDensity (primitiveNeg z) < H * countDensity z := by
  have h (z : Primitive N) := clipGap_scale hr hr' hlh
    (show 0 ≤ countDensity z by unfold countDensity; positivity)
    (2-b*countDensity (primitiveNeg z))
  unfold pairAvg
  rw [sum_pos_iff_of_nonneg (fun z _ => mul_nonneg (weight_pos N).le (h z).1)]
  simp only [mem_univ, true_and, mul_pos_iff_of_pos_left (weight_pos N), fun z => (h z).2]

end FareyProfile
#print axioms FareyProfile.pairGap_nonneg
#print axioms FareyProfile.pairGap_pos_iff
