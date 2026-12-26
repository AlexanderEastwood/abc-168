import GramFibers

/-!
# The real Gram matrix by matching digit blocks

The cross terms of the three-point kernels only see residues modulo
the slope gcd. At or below the lag's initial power of p the entire row
cancels. Above it, a unique sign contributes for each matching lag.
-/
namespace PPR
open scoped Matrix
namespace Gram

def stencil {G : Type} [Neg G] [Zero G] (C : G → G → ℝ) (h g : G) : ℝ :=
  2*(2*C 0 0 - C 0 g - C 0 (-g)) -
    (2*C h 0 - C h g - C h (-g)) -
    (2*C (-h) 0 - C (-h) g - C (-h) (-g))

variable {p r s f e : ℕ} [NeZero p]

theorem entries (d t : Dir p r s) (a b : Lag p s) :
    (rows p r s * (rows p r s)ᵀ) (d,a) (t,b) =
      stencil (fiber d t) (shift r a) (shift r b) := by
  simp only [Matrix.mul_apply,Matrix.transpose_apply,rows,Matrix.of_apply,row,
    stencil,fiber,Finset.mul_sum,←Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro z _
  unfold kern
  ring

def test {p : ℕ} (f : ℕ) (x y : ZMod (p^f)) : ℝ :=
  if x = y then (p:ℝ)^f else 0

theorem reduce (d t : Dir p r s) (a b : Lag p s)
    (hf : f ≤ r+s) (sizes : ∀ x y, fiber d t x y =
      if down hf x = down hf y then (p:ℝ)^f else 0) :
    stencil (fiber d t) (shift r a) (shift r b) =
      stencil (test (p:=p) f) (shift r a) (shift r b) := by
  simp only [stencil,sizes,map_natCast,map_zero,map_neg,test]

omit [NeZero p] in
theorem above (ho : 2 < p) (r : ℕ) (he : 1 ≤ e) (a b : Lag p s) :
    stencil (test (p:=p) (r+e)) (shift r a) (shift r b) = level r e a b := by
  have ha := shift_ne ho r he a
  have hb := shift_ne ho r he b
  have hab := shift_not_neg ho r he a b
  have hba := shift_not_neg ho r he b a
  have h' : -(↑(shift r a) : ZMod (p^(r+e))) ≠ ↑(shift r b) := Ne.symm hba
  have he0 : e ≠ 0 := by omega
  have hit := shift_eq ho r he a b
  by_cases h : agree e a b
  · have eq := hit.mpr h
    have ne : (↑(shift r b): ZMod (p^(r+e))) ≠ -↑(shift r b) :=
      shift_not_neg ho r he b b
    simp [stencil,test,level,he0,h,eq,hb,Ne.symm hb,ne,Ne.symm ne]
    ring
  · have ne := mt hit.mp h
    simp [stencil,test,level,he0,h,ha,hb,Ne.symm hb,hab,h',ne]
    ring

omit [NeZero p] in
theorem evaluate (ho : 2 < p) (r f : ℕ) (a b : Lag p s) :
    stencil (test (p:=p) f) (shift r a) (shift r b) = level r (f-r) a b := by
  by_cases lo : f≤r
  · simp [stencil,test,level,Nat.sub_eq_zero_of_le lo,shift_low lo]
    ring
  · have hf : 1≤f-r := by omega
    have h := above ho r hf a b
    rw [Nat.add_sub_of_le (by omega : r≤f)] at h
    exact h

end Gram

theorem gram_entry {p r s : ℕ} [NeZero p] (hp : Nat.Prime p) (ho : 2 < p) (_hs : 1 ≤ s)
    (i j : Key p r s) :
    ∃ e ≤ s, (∀ k ∈ Finset.Icc 1 s, agree k i.1 j.1 ↔ k ≤ e) ∧
      (rows p r s * (rows p r s)ᵀ) i j = level r e i.2 j.2 := by
  rcases i with ⟨d,a⟩
  rcases j with ⟨t,b⟩
  obtain ⟨f,hf,match_depth,sizes⟩ := Gram.layer hp d t
  refine ⟨f-r,by omega,match_depth,?_⟩
  rw [Gram.entries,Gram.reduce d t a b hf sizes]
  exact Gram.evaluate ho r f a b

#print axioms gram_entry
end PPR
