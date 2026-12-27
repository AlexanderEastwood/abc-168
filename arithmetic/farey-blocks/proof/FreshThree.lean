import FreshPrime
import FiveFifteen

/-!
Adding the absent prime 3 has a strict effect exactly when the three
possible scores straddle 2 for some old primitive column. A common
change of sign puts the larger old density first. Ties at either
extreme do not suffice.
-/
noncomputable section
namespace FareyProfile
open FareyMoment.Digits
open scoped Fin.CommRing

private theorem three_table (z : Primitive 3) :
    (countDensity z = 8/9 ∧ countDensity (primitiveNeg z) = 8/9) ∨
    (countDensity z = 16/27 ∧ countDensity (primitiveNeg z) = 40/27) ∨
    (countDensity z = 40/27 ∧ countDensity (primitiveNeg z) = 16/27) := by
  have hd (u : Primitive 3) := layer_density Nat.prime_three (show 0 < 1 by decide) u
  simp only [hd z,hd (primitiveNeg z)]
  have hneg : (primitiveNeg z).val.2.val = (3-z.val.2.val)%3 := by
    change (-z.val.2).val = _
    rw [Fin.val_neg]
    split
    · rename_i h
      rw [h]
      decide
    · rename_i h
      have hz : z.val.2.val ≠ 0 := fun hv => h (Fin.ext hv)
      omega
  rw [hneg]
  have hv : z.val.2.val < 3 := z.val.2.isLt
  interval_cases z.val.2.val <;> norm_num [layer,baseWeight]

private def spansThree (x y : ℝ) :=
  ∃ u v : Primitive 3, countDensity u*x + countDensity (primitiveNeg u)*y < 2 ∧
    2 < countDensity v*x + countDensity (primitiveNeg v)*y

private theorem spans_swap {x y : ℝ} (h : spansThree x y) : spansThree y x := by
  obtain ⟨u,v,hu,hv⟩ := h
  refine ⟨primitiveNeg u,primitiveNeg v,?_,?_⟩
  · rw [primitiveNeg_inv,add_comm]
    exact hu
  · rw [primitiveNeg_inv,add_comm]
    exact hv

private theorem spans_ordered {x y : ℝ} (hy : 0 ≤ y) (hxy : y ≤ x) :
    spansThree x y ↔
      (8/9*(x+y) < 2 ∨ 16/27*x+40/27*y < 2) ∧ 2 < 40/27*x+16/27*y := by
  constructor
  · rintro ⟨u,v,hu,hv⟩
    have hx := hy.trans hxy
    constructor
    · rcases three_table u with ⟨ha,hb⟩|⟨ha,hb⟩|⟨ha,hb⟩ <;> rw [ha,hb] at hu
      · exact Or.inl (by linarith)
      · exact Or.inr hu
      · exact Or.inr (by linarith)
    · rcases three_table v with ⟨ha,hb⟩|⟨ha,hb⟩|⟨ha,hb⟩ <;> rw [ha,hb] at hv <;> linarith only [hv,hx,hxy]
  · rintro ⟨hl,hu⟩
    obtain ⟨a,ha,ha'⟩ := three_attain (show 0 < 1 by decide)
    norm_num [threeOther] at ha ha'
    have hv : 2 < countDensity (primitiveNeg a)*x +
        countDensity (primitiveNeg (primitiveNeg a))*y := by
      rw [primitiveNeg_inv,ha,ha']
      exact hu
    rcases hl with h|h
    · obtain ⟨u,hu,hu'⟩ := matched_flat Nat.prime_three (show 0 < 1 by decide)
      norm_num at hu hu'
      exact ⟨u,primitiveNeg a,by rw [hu,hu',← mul_add]; exact h,hv⟩
    · exact ⟨a,primitiveNeg a,by rw [ha,ha']; exact h,hv⟩

theorem fresh_three {N : ℕ} [NeZero N] (cop : Nat.Coprime 3 N) (hn : 2 < N) :
    distance N 3 < distance (3*N) 3 ↔ ∃ z : Primitive N,
      let x := countDensity z
      let y := countDensity (primitiveNeg z)
      (8/9*(x+y) < 2 ∨ 16/27*x+40/27*y < 2) ∧ 2 < 40/27*x+16/27*y ∧ y ≤ x := by
  rw [fresh_iff Nat.prime_three (by decide) cop hn]
  have hpos (z : Primitive N) : 0 ≤ countDensity z := by unfold countDensity; positivity
  constructor
  · rintro ⟨z,h⟩
    rcases le_total (countDensity (primitiveNeg z)) (countDensity z) with hle | hle
    · obtain ⟨hl,hu⟩ := (spans_ordered (hpos _) hle).mp h
      exact ⟨z,hl,hu,hle⟩
    · obtain ⟨hl,hu⟩ := (spans_ordered (hpos _) hle).mp (spans_swap h)
      refine ⟨primitiveNeg z,?_⟩
      dsimp only
      rw [primitiveNeg_inv]
      exact ⟨hl,hu,hle⟩
  · rintro ⟨z,hl,hu,hle⟩
    exact ⟨z,(spans_ordered (hpos _) hle).mpr ⟨hl,hu⟩⟩

end FareyProfile
#print axioms FareyProfile.fresh_three
