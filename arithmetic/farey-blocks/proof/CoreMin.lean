import DensityFloor
import ThreeMinimum

/-! One joint orientation is used on every prime factor. The factor at
3 contributes its weighted minimum, while the other factors can be
inserted at any density attainable in both orientations at once. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits

def coreX (k : ℕ) : ℝ := if k = 0 then 1 else 16/27
def coreY (k : ℕ) : ℝ := if k = 0 then 1 else threeOther k

private theorem core_split {l m : ℕ} [NeZero l] [NeZero m] (c : l.Coprime m)
    (z : Primitive (l*m)) :
    countDensity z = countDensity (primitiveCRT c z).1 * countDensity (primitiveCRT c z).2 := by
  have h : localCount z = localCount (primitiveCRT c z).1 * localCount (primitiveCRT c z).2 :=
    orientedCRT c z
  unfold countDensity
  rw [Fintype.card_congr (primitiveCRT c),Fintype.card_prod,h]
  push_cast
  ring

private theorem core_three {k e : ℕ} (he : 0 < e) (z : Primitive (3^k)) :
    ((e:ℝ)+1)*coreX k+coreY k ≤
      ((e:ℝ)+1)*countDensity z+countDensity (primitiveNeg z) := by
  by_cases hk : k = 0
  · subst k
    obtain ⟨x,hx,hy⟩ := matched_one
    have hz : z = x := Subtype.ext (@Subsingleton.elim (Pair 1) _ _ _)
    rw [hz,hx,hy]
    simp [coreX,coreY]
  rw [coreX,coreY,ite_eq_right hk,ite_eq_right hk]
  exact three_minimum (Nat.pos_of_ne_zero hk) he z

private theorem core_nonneg (m : ℕ) : 0 ≤ floorDensity m := by
  apply Finset.prod_nonneg
  intro p hp
  have h : (2:ℝ) ≤ p := by exact_mod_cast (Nat.mem_primeFactors.mp hp).1.two_le
  have hr : 1/(p:ℝ) ≤ 1/2 := one_div_le_one_div_of_le (by norm_num) h
  have hr' : 0 ≤ 1/(p:ℝ) := by positivity
  exact mul_nonneg (by nlinarith) (by linarith)

theorem core_min {k m e : ℕ} [NeZero m] (ho : Odd m) (hc : Nat.Coprime 3 m)
    (he : 0 < e) (z : Primitive (3^k*m)) :
    (((e:ℝ)+1)*coreX k+coreY k)*floorDensity m ≤
      ((e:ℝ)+1)*countDensity z + countDensity (primitiveNeg z) := by
  have h := hc.pow_left k
  rw [core_split h,core_split h (primitiveNeg z),fourNegCRT h]
  refine (mul_le_mul_of_nonneg_right (core_three he (primitiveCRT h z).1)
    (core_nonneg m)).trans ?_
  rw [add_mul,mul_assoc]
  have hf := density_floor m (NeZero.pos m) ho
  exact add_le_add
    (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (hf _) (by unfold countDensity; positivity))
      (by positivity))
    (mul_le_mul_of_nonneg_left (hf _) (by unfold countDensity; positivity))

theorem core_at {k m : ℕ} [NeZero m] (hc : Nat.Coprime 3 m) {t : ℝ}
    (h : matched m t) :
    ∃ z : Primitive (3^k*m), countDensity z = coreX k*t ∧
      countDensity (primitiveNeg z) = coreY k*t := by
  have hx : ∃ x : Primitive (3^k), countDensity x = coreX k ∧
      countDensity (primitiveNeg x) = coreY k := by
    by_cases hk : k = 0
    · subst k
      exact matched_one
    simp only [coreX,coreY,ite_eq_right hk]
    exact three_attain (Nat.pos_of_ne_zero hk)
  obtain ⟨x,hx,hy⟩ := hx
  obtain ⟨y,ha,hb⟩ := h
  have c := hc.pow_left k
  refine ⟨(primitiveCRT c).symm (x,y),?_,?_⟩
  · rw [core_split c,Equiv.apply_symm_apply]
    exact congrArg₂ (· * ·) hx ha
  · rw [core_split c,fourNegCRT c,Equiv.apply_symm_apply]
    exact congrArg₂ (· * ·) hy hb

end FareyProfile
#print axioms FareyProfile.core_min
#print axioms FareyProfile.core_at
