import Farey

/-!
Fourth moments computed from one diagonal entry for each modulus.
For the determinant graph, the usual transitive action of SL₂ takes (1,0)
to any primitive pair and preserves both signs and adjacency. That argument,
proved in Fourth.lean, connects this calculation with the actual trace.
We verify the vertex counts, the three fourth-power diagonals at (1,0),
and the numerical incompatibility with the proposed product formula.
-/

namespace FareyMoment

abbrev Pair (n : ℕ) := Fin n × Fin n
variable {n : ℕ} [NeZero n]

def idx (a : Pair n) : ℕ := n * a.1.val + a.2.val

def canon (a : Pair n) : Bool :=
  Nat.gcd (Nat.gcd a.1.val a.2.val) n == 1 && decide (idx a ≤ idx (-a))

def verts (n : ℕ) [NeZero n] : List (Pair n) :=
  ((List.finRange n).flatMap fun x => (List.finRange n).map fun y => (x,y)).filter canon

def adjacent (a b : Pair n) : Bool :=
  let det := a.1*b.2 - a.2*b.1
  det == 1 || det == -1

def diagonal (n : ℕ) [NeZero n] : ℕ :=
  let neighbors := (verts n).filter (adjacent (1,0))
  ((verts n).map fun b => ((neighbors.filter (adjacent b)).length)^2).sum

def total (n : ℕ) [NeZero n] := (verts n).length * diagonal n

set_option maxRecDepth 50000
set_option maxHeartbeats 8000000

theorem count_three : (verts 3).length = 4 := by decide
theorem count_eight : (verts 8).length = 24 := by decide
theorem count_full : (verts 24).length = 192 := by decide
theorem diag_three : diagonal 3 = 21 := by decide
theorem diag_eight : diagonal 8 = 224 := by decide
theorem diag_full : diagonal 24 = 2784 := by decide

theorem observed : total 24 = 534528 := by
  unfold total
  rw [count_full, diag_full]

theorem predicted :
    total 8 * total 3 + ((verts 24).length / 2) * 24^2 = 506880 := by
  unfold total
  rw [count_three, diag_three, count_eight, diag_eight, count_full]
  decide

theorem different :
    total 24 ≠ total 8 * total 3 + ((verts 24).length / 2) * 24^2 := by
  rw [observed, predicted]
  decide

end FareyMoment
