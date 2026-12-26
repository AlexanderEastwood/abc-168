import PrimeABC
namespace ABC168
open Fin.NatCast
open Lean.Grind
variable {n : Nat} [NeZero n]

/-- For every even modulus, both entries of a visited pair stay odd.
    This uses the original pair moves without division by two. -/
theorem reachParity (even : 2 ∣ n) {x y : Fin n} (r : Reach x y) :
    x.val % 2 = 1 ∧ y.val % 2 = 1 := by
  have step (a b t : Fin n) (e : a - b = 2*t) : a.val % 2 = b.val % 2 :=
    (reduceMod even a b).mp ((idealChar even _).mpr ⟨t,by grind⟩)
  induction r with
  | seed =>
    have one : (1 : Fin n).val % 2 = 1 := reduceCast (i:=1) even (by decide)
    exact ⟨one,(step 3 1 1 (by grind)).trans one⟩
  | @A a b _ ih => exact ⟨ih.1,(step _ b a (by grind)).trans ih.2⟩
  | @B a b _ ih => exact ⟨ih.2,(step _ a b (by grind)).trans ih.1⟩
  | @C a b _ ih => exact ⟨ih.2,(step _ a (b-a) (by grind)).trans ih.1⟩

/-- The primitive pair (1,0) witnesses failure of the odd-prime reachability
    criterion at all positive powers of two. -/
theorem evenMissing (even : 2 ∣ n) : ¬ Reach (1 : Fin n) 0 := by
  intro h
  have impossible := (reachParity even h).2
  simp at impossible

#print axioms reachParity
#print axioms evenMissing
end ABC168
