import Mathlib

/-!
A finite check of two rows in the level-24 Farey graph.

Vertices are primitive pairs up to simultaneous negation. A row may use
either sign. The intermediate vertex in a two-step walk uses exactly the
lexicographically earlier sign. The common-neighbor count is the off-diagonal
entry of A² and hence of A² − 24 I. This file checks that entry comparison
only. The complete fourth trace is proved in Fourth.lean.
-/

namespace Farey24

abbrev Pair := Fin 24 × Fin 24

def prim (a : Pair) : Bool := Nat.gcd (Nat.gcd a.1.val a.2.val) 24 == 1

def label (a : Pair) : ℕ := 24 * a.1.val + a.2.val

def canonical (a : Pair) : Bool := prim a && decide (label a ≤ label (-a))

def adjacent (a b : Pair) : Bool :=
  let det := a.1 * b.2 - a.2 * b.1
  det == 1 || det == 23

def pairs : List Pair :=
  (List.finRange 24).flatMap fun x => (List.finRange 24).map fun y => (x, y)

def verts : List Pair := pairs.filter canonical

def square (a b : Pair) : ℕ :=
  (verts.filter fun v => adjacent a v && adjacent v b).length

def same (a b : Pair) : Bool := a == b || a == -b

def f : Pair := (1, 0)
def f' : Pair := (17, 0)
def g : Pair := (1, 12)

theorem data :
    Nat.Coprime 8 3 ∧ 8 % 4 ≠ 2 ∧ 3 % 4 ≠ 2 ∧
    (17 : ℕ) % 8 = 1 ∧ (17 : ℕ) % 3 = 2 ∧ f' = (17*f.1, 17*f.2) ∧
    prim f ∧ prim f' ∧ prim g ∧ same f f' = false ∧
    same f g = false ∧ same f' g = false := by decide

set_option maxRecDepth 10000
set_option maxHeartbeats 8000000

theorem size : verts.length = 192 := by decide

theorem left : square f g = 12 := by decide

theorem right : square f' g = 0 := by decide

theorem unequal : square f g ≠ square f' g := by
  rw [left, right]
  decide

end Farey24

#print axioms Farey24.unequal
