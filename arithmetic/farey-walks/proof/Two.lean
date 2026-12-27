import Three
import Profile

/-!
At length two the oriented image of (a,b) is (ab-1,b). A unit second
coordinate determines a unique word in each orientation. At any other
second coordinate, divisibility of x+1 or 1-x is necessary for support.

The separate analytic estimate takes as input the overlap bounds arising
from the unit event and the exceptional nonunit support. It does not
assume equality between Euclidean and total variation distance.
-/

namespace FareyMoment.Digits
open scoped Fin.CommRing
variable {n : ℕ} [NeZero n]

theorem two_word (w : Fin 2 → Fin n) :
    (run (initial n) w).u = (w 0 * w 1 - 1, w 1) := by
  change (w 1 * (w 0 * 1 + 0) + -1, w 1 * (w 0 * 0 + 1) + -0) = _
  apply Prod.ext <;> dsimp <;> ring

theorem two_iff (w : Fin 2 → Fin n) (x d : Fin n) :
    (run (initial n) w).u = (x,d) ↔ w 1 = d ∧ w 0*d = x+1 := by
  rw [two_word, Prod.mk.injEq, sub_eq_iff_eq_add]
  constructor
  · rintro ⟨h,rfl⟩
    exact ⟨rfl,h⟩
  · rintro ⟨rfl,h⟩
    exact ⟨h,rfl⟩

theorem two_support (x d : Fin n) :
    (∃ w : Fin 2 → Fin n, (run (initial n) w).u = (x,d)) ↔ d ∣ x+1 := by
  constructor
  · rintro ⟨w,h⟩
    exact ⟨w 0, ((two_iff _ _ _).mp h).2.symm.trans (mul_comm _ _)⟩
  · rintro ⟨a,ha⟩
    exact ⟨![a,d], (two_iff _ _ _).mpr ⟨rfl,(mul_comm a d).trans ha.symm⟩⟩

theorem two_unit (x d : Fin n) (hd : IsUnit d) :
    ∃! w : Fin 2 → Fin n, (run (initial n) w).u = (x,d) := by
  obtain ⟨w,hw⟩ := (two_support x d).mpr hd.dvd
  refine ⟨w,hw,?_⟩
  intro v hv
  obtain ⟨hv1,hv0⟩ := (two_iff _ _ _).mp hv
  obtain ⟨hw1,hw0⟩ := (two_iff _ _ _).mp hw
  funext i
  fin_cases i
  · exact hd.mul_right_cancel (hv0.trans hw0.symm)
  · exact hv1.trans hw1.symm

private theorem two_signs (w : Fin 2 → Fin n) (y : Vertex n) :
    endpoint (initial n) w = y ↔
      (run (initial n) w).u = y.val ∨ (run (initial n) w).u = -y.val := by
  constructor
  · intro h
    have he : rep (run (initial n) w).u = y.val := congrArg Subtype.val h
    unfold rep at he
    split at he
    · exact Or.inl he
    · exact Or.inr (neg_eq_iff_eq_neg.mp he)
  · intro h
    apply unique_sign
    change rep (run (initial n) w).u = y.val ∨ rep (run (initial n) w).u = -y.val
    unfold rep
    split
    · exact h
    · rcases h with h|h <;> simp [h]

theorem two_signed_support (y : Vertex n) :
    (∃ w : Fin 2 → Fin n, endpoint (initial n) w = y) ↔
      y.val.2 ∣ y.val.1+1 ∨ y.val.2 ∣ 1-y.val.1 := by
  simp only [two_signs, exists_or]
  change ((∃ w : Fin 2 → Fin n, (run (initial n) w).u = (y.val.1,y.val.2)) ∨
    (∃ w : Fin 2 → Fin n, (run (initial n) w).u = (-y.val.1,-y.val.2))) ↔ _
  rw [two_support, two_support, neg_dvd, neg_add_eq_sub]

theorem two_kernel (hn : 2 < n) (y : Vertex n) (hd : IsUnit y.val.2) :
    (A n ^ 2) (base n) y = 2 := by
  have one (x d : Fin n) (hu : IsUnit d) :
      (Finset.univ.filter (fun w : Fin 2 → Fin n =>
        (run (initial n) w).u = (x,d))).card = 1 := by
    obtain ⟨v,hv,h⟩ := two_unit x d hu
    apply Finset.card_eq_one.mpr
    refine ⟨v, ?_⟩
    ext w
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_singleton]
    exact ⟨h w, fun e => e.symm ▸ hv⟩
  rw [← initial_vertex, ← word_count hn]
  simp only [two_signs]
  rw [Finset.filter_or, Finset.card_union_of_disjoint]
  · exact congrArg₂ Nat.add (one y.val.1 y.val.2 hd) (one (-y.val.1) (-y.val.2) hd.neg)
  · exact Finset.disjoint_filter.mpr fun _ _ ha hb => vertex_not_fixed hn y (ha.symm.trans hb)

end FareyMoment.Digits

noncomputable section
namespace FareyProfile
open Real

def unitMass (l : List ℝ) := (l.map fun r => 1-r).prod
def exceptional (l : List ℝ) := (l.map fun r => 2*r^2/(1-r^2)).sum

theorem two_est {l : List ℝ} (h : Good l) :
    0 ≤ unitMass l ∧ unitMass l ≤ exp (-l.sum) ∧
    exp (-l.sum) - unitMass l ≤ sq l ∧ exceptional l ≤ 9/4 * sq l := by
  induction l with
  | nil => norm_num [unitMass,exceptional,sq]
  | cons r l ih =>
    obtain ⟨hr,hu⟩ := h r (by simp)
    have hl : Good l := fun x hx => h x (by simp [hx])
    obtain ⟨a,b,c,d⟩ := ih hl
    have hm : 0 ≤ 1-r := by linarith
    have he : 1-r ≤ exp (-r) := by linarith [Real.add_one_le_exp (-r)]
    have ht : exp (-r) - (1-r) ≤ r^2 := by
      have e : exp (-r)*(1+r) ≤ 1 := by
        rw [Real.exp_neg, inv_mul_le_iff₀ (exp_pos r), mul_one]
        linarith [Real.add_one_le_exp r]
      apply le_of_mul_le_mul_right _ (show 0 < 1+r by positivity)
      linarith only [e, pow_nonneg hr 3]
    have hs : exp (-l.sum) ≤ 1 :=
      Real.exp_le_one_iff.mpr (neg_nonpos.mpr (List.sum_nonneg (fun x hx => (hl x hx).1)))
    have hz : 2*r^2/(1-r^2) ≤ 9/4*r^2 := by
      have hd : 0 < 1-r^2 := by nlinarith
      rw [div_le_iff₀ hd]
      nlinarith [mul_nonneg (sq_nonneg r) (show 0 ≤ 1/9-r^2 by nlinarith)]
    simp only [show unitMass (r::l) = (1-r)*unitMass l by simp [unitMass],
      show exceptional (r::l) = 2*r^2/(1-r^2) + exceptional l by simp [exceptional],
      show sq (r::l) = r^2 + sq l by simp [sq], List.sum_cons, neg_add, exp_add]
    refine ⟨mul_nonneg hm a, mul_le_mul he b a (exp_pos _).le, ?_, by linarith⟩
    linarith only [c, ht, mul_le_of_le_one_right (sub_nonneg.mpr he) hs,
      mul_le_of_le_one_left (sub_nonneg.mpr b) (show 1-r ≤ 1 by linarith)]

theorem two_profile_aux {l : List ℝ} (h : Good l) {D : ℝ}
    (lo : 1 - unitMass l - exceptional l ≤ D) (hi : D ≤ 1 - unitMass l) :
    |D - (1-exp (-l.sum))| ≤ 9/4 * sq l := by
  obtain ⟨_,b,c,d⟩ := two_est h
  rw [abs_le]
  constructor <;> linarith

theorem two_profile {l : List ℝ} (h : Good l) {D : ℝ}
    (lo : 1 - unitMass l - exceptional l ≤ D) (hi : D ≤ 1 - unitMass l) :
    |D - (1-exp (-l.sum))| ≤ 3 * sq l := by
  linarith [two_profile_aux h lo hi, abs_nonneg (D - (1-exp (-l.sum)))]

/-- A finite probability formulation. The unit event contributes its full
walk mass to the overlap. Outside that event all remaining support lies
inside the exceptional set, whose stationary mass is bounded separately. -/
theorem two_tv {X : Type*} [Fintype X] {μ F : X → ℝ} {l : List ℝ}
    (h : Good l) (w : ∀ x, 0 ≤ μ x) (f : ∀ x, 0 ≤ F x)
    (hμ : ∑ x, μ x = 1) (m : ∑ x, μ x * F x = 1)
    (U E : X → Prop) [DecidablePred U] [DecidablePred E]
    (u : ∀ x, U x → F x ≤ 1)
    (support : ∀ x, ¬U x → ¬E x → F x = 0)
    (um : (∑ x, if U x then μ x * F x else 0) = unitMass l)
    (em : (∑ x, if E x then μ x else 0) ≤ exceptional l) :
    |(∑ x, |μ x * F x - μ x|)/2 - (1-exp (-l.sum))| ≤ 3 * sq l := by
  rw [overlap_tv w hμ m]
  apply two_profile h
  · have ub : (∑ x, μ x * min 1 (F x)) ≤
        ∑ x, ((if U x then μ x * F x else 0) + (if E x then μ x else 0)) := by
      apply Finset.sum_le_sum
      intro x _
      by_cases hu : U x
      · rw [ite_eq_left hu, min_eq_right (u x hu)]
        exact le_add_of_nonneg_right (by split <;> first | exact w x | exact le_rfl)
      rw [ite_eq_right hu, zero_add]
      by_cases he : E x
      · rw [ite_eq_left he]
        exact mul_le_of_le_one_right (w x) (min_le_left _ _)
      simp [he, support x hu he]
    rw [Finset.sum_add_distrib,um] at ub
    linarith
  · have lb : (∑ x, if U x then μ x * F x else 0) ≤ ∑ x, μ x * min 1 (F x) := by
      apply Finset.sum_le_sum
      intro x _
      by_cases hu : U x
      · rw [ite_eq_left hu, min_eq_right (u x hu)]
      rw [ite_eq_right hu]
      exact mul_nonneg (w x) (le_min zero_le_one (f x))
    rw [um] at lb
    linarith

end FareyProfile
#print axioms FareyMoment.Digits.two_kernel
#print axioms FareyMoment.Digits.two_signed_support
#print axioms FareyProfile.two_profile
#print axioms FareyProfile.two_tv
