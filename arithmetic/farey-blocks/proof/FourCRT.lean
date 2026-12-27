import FourDef

/-! The oriented law at four steps factors under Chinese remaindering.
A fixed leading digit acts on the remaining oriented column, preserving
primitivity by its determinant-one action. -/
noncomputable section
namespace FareyProfile

open FareyMoment FareyMoment.Digits
open scoped Fin.CommRing

private def predColumn {n : ℕ} [NeZero n] (x : Primitive n) (b : Fin n) : Primitive n :=
  ⟨(x.val.2,b*x.val.2-x.val.1), by
    obtain ⟨v,hv⟩ := x.property
    refine ⟨(v.2,b*v.2-v.1),?_⟩
    rw [← hv]
    simp only [det]
    ring⟩

variable {l m : ℕ} [NeZero l] [NeZero m]

private theorem predCRT (c : l.Coprime m) (x : Primitive (l*m)) (b : Fin (l*m)) :
    primitiveCRT c (predColumn x b) =
      (predColumn (primitiveCRT c x).1 (finCRT c b).1,
       predColumn (primitiveCRT c x).2 (finCRT c b).2) := by
  apply Prod.ext <;> apply Subtype.ext
  · change ((finCRT c x.val.2).1,(finCRT c (b*x.val.2-x.val.1)).1) = _
    rw [map_sub,map_mul]
    rfl
  · change ((finCRT c x.val.2).2,(finCRT c (b*x.val.2-x.val.1)).2) = _
    rw [map_sub,map_mul]
    rfl

private theorem fourCountCRT (c : l.Coprime m) (x : Primitive (l*m)) :
    fourCount x = fourCount (primitiveCRT c x).1 * fourCount (primitiveCRT c x).2 := by
  let f {n : ℕ} [NeZero n] (z : Primitive n) (b : Fin n) := localCount (predColumn z b)
  let z := primitiveCRT c x
  have h (b : Fin (l*m)) : f x b = f z.1 (finCRT c b).1 * f z.2 (finCRT c b).2 := by
    have he := orientedCRT c (predColumn x b)
    rw [predCRT] at he
    exact he
  change (∑ b, f x b) = (∑ b, f z.1 b) * ∑ b, f z.2 b
  rw [← Equiv.sum_comp (finCRT c).symm.toEquiv, Fintype.sum_prod_type, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro a _
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro b _
  change f x ((finCRT c).symm (a,b)) = _
  rw [h, (finCRT c).apply_symm_apply]

theorem fourCRT (c : l.Coprime m) (x : Primitive (l*m)) :
    fourMass x = fourMass (primitiveCRT c x).1 * fourMass (primitiveCRT c x).2 := by
  unfold fourMass
  rw [fourCountCRT c, Nat.cast_mul, Nat.cast_mul, mul_pow, div_mul_div_comm]

end FareyProfile
#print axioms FareyProfile.fourCRT
