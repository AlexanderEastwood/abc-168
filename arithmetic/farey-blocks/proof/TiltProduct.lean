import Transition
import TiltLocal
import TiltBaseline
import TiltProjection

/-! The local exponential tests tensor before the global sign quotient.
The test need not be sign invariant. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset Real
open scoped Fin.CommRing
variable {l m n : ℕ} [NeZero l] [NeZero m] [NeZero n]

theorem distance_oriented (hn : 2 < n) :
    distance n 3 = tv (symmetrize primitiveNeg (threeMass (n:=n))) (fun _ => uniformWeight n) := by
  let e := (vertexSheets hn).symm
  let proj := fun z => (e z).1
  have hproj : ∀ z, proj z = (e z).1 := fun _ => rfl
  have eq : (fun y => (step n ^ 3) (base n) y) = push proj threeMass := by
    funext y
    rw [transition_three hn, pair_sum e proj hproj]
    rfl
  have hσ (z : Primitive n) : e (primitiveNeg z) = flipBit (e z) := by
    apply e.symm.injective
    rw [Equiv.symm_apply_apply]
    apply Subtype.ext
    have h := vertexSheets_flip hn (e z)
    change _ = -((e.symm (e z)).val) at h
    rw [Equiv.symm_apply_apply] at h
    exact h.symm
  rw [distance,eq]
  simp only [uniformWeight,one_div]
  exact tv_orbits_flat e proj primitiveNeg hproj hσ threeMass

def Tiltable (n : ℕ) [NeZero n] (a : ℝ) : Prop :=
  ∃ w : Primitive n → ℝ, (∀ z, 0 < w z) ∧
    (∑ z, threeMass z * w z) ≤ exp (-a*(5/12)) ∧
    (∑ z, uniformWeight n / w z) ≤ exp (a*(3/8))

theorem oriented_split (c : l.Coprime m) (x : Primitive (l*m)) :
    threeMass x = threeMass (primitiveCRT c x).1 * threeMass (primitiveCRT c x).2 := by
  have eq : localCount x = localCount (primitiveCRT c x).1 * localCount (primitiveCRT c x).2 :=
    orientedCRT c x
  unfold threeMass
  rw [eq,Nat.cast_mul,Nat.cast_mul,mul_pow,div_mul_div_comm]

theorem tilt_join (c : l.Coprime m) {a b : ℝ} (h : Tiltable l a) (k : Tiltable m b) :
    Tiltable (l*m) (a+b) := by
  obtain ⟨f,hf,hf1,hf2⟩ := h
  obtain ⟨g,hg,hg1,hg2⟩ := k
  let E := primitiveCRT c
  refine ⟨fun z => f (E z).1 * g (E z).2,fun _ => mul_pos (hf _) (hg _),?_,?_⟩
  · rw [neg_add,add_mul,exp_add,← Equiv.sum_comp E.symm,Fintype.sum_prod_type]
    refine le_trans (le_of_eq ?_) (mul_le_mul hf1 hg1
      (sum_nonneg fun z _ => mul_nonneg (by unfold threeMass; positivity) (hg z).le)
      (exp_pos _).le)
    rw [sum_mul]
    refine sum_congr rfl fun x _ => ?_
    rw [mul_sum]
    refine sum_congr rfl fun y _ => ?_
    rw [oriented_split c]
    simp only [show primitiveCRT c = E from rfl,Equiv.apply_symm_apply]
    ring
  · rw [add_mul,exp_add,← Equiv.sum_comp E.symm,Fintype.sum_prod_type]
    refine le_trans (le_of_eq ?_) (mul_le_mul hf2 hg2
      (sum_nonneg fun z _ => div_nonneg (by unfold uniformWeight; positivity) (hg z).le)
      (exp_pos _).le)
    rw [sum_mul]
    refine sum_congr rfl fun x _ => ?_
    rw [mul_sum]
    refine sum_congr rfl fun y _ => ?_
    simp only [statCRT c,Equiv.apply_symm_apply,div_mul_div_comm]

theorem tilt_exists (n : ℕ) (hn : 0 < n) (ho : Odd n) : ∀ [NeZero n], Tiltable n (alpha n) := by
  refine odd_induction (P:=fun m => ∀ [NeZero m], Tiltable m (alpha m)) ?_ ?_ n hn ho
  · intro _
    refine ⟨fun _ => 1, fun _ => zero_lt_one,?_,?_⟩
    · simp [alpha,threeMass_sum]
    · simp only [div_one,stat_sum]
      simp [alpha]
  · intro p e m hp ho he hm _ hc ih _
    let : NeZero p := ⟨hp.ne_zero⟩
    let : NeZero m := ⟨hm.ne'⟩
    rw [alpha,prime_sum hp he hm hc]
    exact tilt_join hc ⟨tilt p,tilt_positive p,tilt_local hp he ho⟩ (@ih ‹NeZero m›)
end FareyProfile
#print axioms FareyProfile.tilt_exists
#print axioms FareyProfile.distance_oriented
