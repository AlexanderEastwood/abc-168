import Counts
import FareyCRT

/-! Binary Chinese remaindering for primitive vectors and the exact
three-digit endpoint counts before the global sign projection. -/

namespace FareyMoment.Digits
open scoped Fin.CommRing
variable {l m : ℕ} [NeZero l] [NeZero m]

/-- Primitivity is tested separately in the two coprime factors. -/
def primitiveCRT (c : l.Coprime m) :
    Primitive (l*m) ≃ Primitive l × Primitive m :=
  (Equiv.subtypeEquiv (pairCRT c) (unimodCRT c)).trans Equiv.subtypeProdEquivProd

theorem primitiveCRT_val (c : l.Coprime m) (x : Primitive (l*m)) :
    ((primitiveCRT c x).1.val, (primitiveCRT c x).2.val) = pairCRT c x.val := rfl

/-- Split each of the three digits by the same ring equivalence. -/
def wordCRT (c : l.Coprime m) :
    (Fin 3 → Fin (l*m)) ≃ (Fin 3 → Fin l) × (Fin 3 → Fin m) :=
  (Equiv.arrowCongr (Equiv.refl (Fin 3)) (finCRT c).toEquiv).trans
    (Equiv.arrowProdEquivProdArrow (Fin 3) (fun _ => Fin l) (fun _ => Fin m))

theorem three_wordCRT (c : l.Coprime m) (w : Fin 3 → Fin (l*m)) :
    pairCRT c (run (initial (l*m)) w).u =
      ((run (initial l) (wordCRT c w).1).u, (run (initial m) (wordCRT c w).2).u) := by
  rw [three_word, three_word, three_word]
  change (((finCRT c (w 0 * (w 1 * w 2 - 1) - w 2)).1,
           (finCRT c (w 1 * w 2 - 1)).1),
          ((finCRT c (w 0 * (w 1 * w 2 - 1) - w 2)).2,
           (finCRT c (w 1 * w 2 - 1)).2)) = _
  rw [map_sub, map_mul, map_sub, map_mul, map_one]
  rfl

/-- The same digit equivalence restricts to the prescribed endpoint fibers. -/
def orientedWordsCRT (c : l.Coprime m) (x : Primitive (l*m)) :
    OrientedWords x.val.1 x.val.2 ≃
      OrientedWords (primitiveCRT c x).1.val.1 (primitiveCRT c x).1.val.2 ×
      OrientedWords (primitiveCRT c x).2.val.1 (primitiveCRT c x).2.val.2 := by
  refine (Equiv.subtypeEquiv (wordCRT c) ?_).trans Equiv.subtypeProdEquivProd
  intro w
  change (run (initial (l*m)) w).u = x.val ↔
    (run (initial l) (wordCRT c w).1).u = (primitiveCRT c x).1.val ∧
    (run (initial m) (wordCRT c w).2).u = (primitiveCRT c x).2.val
  rw [← (pairCRT c).injective.eq_iff, three_wordCRT, ← primitiveCRT_val, Prod.mk.injEq]

theorem orientedCRT (c : l.Coprime m) (x : Primitive (l*m)) :
    orientedCount x.val.1 x.val.2 =
      orientedCount (primitiveCRT c x).1.val.1 (primitiveCRT c x).1.val.2 *
      orientedCount (primitiveCRT c x).2.val.1 (primitiveCRT c x).2.val.2 := by
  unfold orientedCount
  rw [Fintype.card_congr (orientedWordsCRT c x), Fintype.card_prod]

end FareyMoment.Digits

#print axioms FareyMoment.Digits.primitiveCRT_val
#print axioms FareyMoment.Digits.three_wordCRT
#print axioms FareyMoment.Digits.orientedCRT
