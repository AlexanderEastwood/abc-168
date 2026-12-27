import Consequences
import Bounds

/-! Convert the spectral obstruction into statements about actual word counts. -/
noncomputable section
namespace FareyMoment.Walk
open Digits

def wordMass {n : ℕ} [NeZero n] (f : Frame n) (t : ℕ) (y : Vertex n) : ℝ :=
  ((Finset.univ.filter (fun w : Fin t → Fin n => endpoint f w = y)).card : ℝ) /
  (Fintype.card (Fin t → Fin n) : ℝ)

theorem word_law {n : ℕ} [NeZero n] (h : 2 < n) (f : Frame n) (t : ℕ) (y : Vertex n) :
    wordMass f t y = (step n ^ t) f.vertex y := probability_eq_walk h f t y

theorem level15_every_return (x : Vertex 15) :
    1 / (96:ℝ) + (1 / (3:ℝ)) ^ 16 < (step 15 ^ 16) x x := by
  obtain ⟨i,hi⟩ := FareyMoment.return_rate_fails
  have he : (step 15 ^ 16) i i = (realA 15 ^ 16) i i / 15 ^ 16 := by
    rw [step,smul_pow,Matrix.smul_apply,smul_eq_mul,inv_pow,div_eq_mul_inv,mul_comm]
    norm_num
  rw [← he,farey_return] at hi
  rwa [farey_return]

theorem level15_word_return (f : Frame 15) :
    (1 / (3:ℝ)) ^ 16 < wordMass f 16 f.vertex - 1 / 96 := by
  rw [word_law (by decide)]
  linarith [level15_every_return f.vertex]

set_option maxRecDepth 50000 in
set_option maxHeartbeats 8000000 in
theorem level15_word_error (f : Frame 15) :
    ((1 / (3:ℝ)) ^ 8)^2 <
      ∑ y : Vertex 15, (wordMass f 8 y - 1 / 96)^2 := by
  have card : Fintype.card (Vertex 15) = 96 := by rw [vertex_card]; decide
  have hx := return_identity (step_hermitian 15) (step_rows (n:=15) (by decide)) 8 f.vertex
  rw [card] at hx
  norm_num only [Nat.cast_ofNat, one_div, show 2*8 = 16 by decide] at hx
  simp_rw [word_law (n:=15) (by decide)]
  rw [hx, ← pow_mul]
  linarith [level15_every_return f.vertex]

end FareyMoment.Walk
#print axioms FareyMoment.Walk.level15_word_return
#print axioms FareyMoment.Walk.level15_word_error
