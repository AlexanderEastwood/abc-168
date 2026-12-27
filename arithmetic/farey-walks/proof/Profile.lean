import Mathlib

/-!
Quantitative comparison of two marked counts with independent Poisson sums.
All estimates are uniform in the sum of the reciprocal primes. The input
list contains one r = 1/p per distinct odd prime. No primality is needed.
-/
noncomputable section
namespace FareyProfile
open Real
abbrev Test := ℕ → ℕ → ℝ
def Bounded (f : Test) : Prop := ∀ i j, 0 ≤ f i j ∧ f i j ≤ 1
def rate (r : ℝ) := r / (1-r^2)
def Good (l : List ℝ) : Prop := ∀ r ∈ l, 0 ≤ r ∧ r ≤ 1/3
def sq (l : List ℝ) := (l.map fun r => r^2).sum

def mass (r : ℝ) (k : ℕ) := Real.exp (-r) * (r^k / k.factorial)
def joint (r : ℝ) (z : ℕ × ℕ) := mass r z.1 * mass r z.2

theorem unit_mass (r : ℝ) : HasSum (mass r) 1 := by
  have h := (NormedSpace.expSeries_div_hasSum_exp r).mul_left (Real.exp (-r))
  rwa [← Real.exp_eq_exp_ℝ,← Real.exp_add,neg_add_cancel,Real.exp_zero] at h

theorem mass_nn {r : ℝ} (hr : 0 ≤ r) (k : ℕ) : 0 ≤ mass r k := by
  unfold mass
  positivity

theorem joint_nn {r : ℝ} (hr : 0 ≤ r) (z : ℕ × ℕ) : 0 ≤ joint r z :=
  mul_nonneg (mass_nn hr _) (mass_nn hr _)

theorem joint_one {r : ℝ} (hr : 0 ≤ r) : HasSum (joint r) 1 := by
  have h := unit_mass r
  have s : Summable (joint r) := h.summable.mul_of_nonneg h.summable (mass_nn hr) (mass_nn hr)
  have e := h.mul_eq h s.hasSum
  rw [one_mul] at e
  rw [e]
  exact s.hasSum

def poisStep (r : ℝ) (f : Test) : Test := fun i j =>
  ∑' z : ℕ × ℕ, joint r z * f (i+z.1) (j+z.2)

variable {r : ℝ} {f : Test}
theorem integrable_test (hr : 0 ≤ r) (hf : Bounded f) (i j : ℕ) :
    Summable (fun z : ℕ × ℕ => joint r z * f (i+z.1) (j+z.2)) :=
  (joint_one hr).summable.of_nonneg_of_le (fun z => mul_nonneg (joint_nn hr z) (hf _ _).1)
    (fun z => mul_le_of_le_one_right (joint_nn hr z) (hf _ _).2)

theorem pois_bounded (hr : 0 ≤ r) (hf : Bounded f) : Bounded (poisStep r f) := by
  intro i j
  refine ⟨tsum_nonneg fun z => mul_nonneg (joint_nn hr z) (hf _ _).1,?_⟩
  rw [← (joint_one hr).tsum_eq]
  exact (integrable_test hr hf i j).tsum_le_tsum
    (fun z => mul_le_of_le_one_right (joint_nn hr z) (hf _ _).2) (joint_one hr).summable

theorem complement (hr : 0 ≤ r) (hf : Bounded f) (i j : ℕ) :
    poisStep r (fun a b => 1 - f a b) i j = 1 - poisStep r f i j := by
  unfold poisStep
  simp only [mul_sub, mul_one]
  rw [(joint_one hr).summable.tsum_sub (integrable_test hr hf i j),(joint_one hr).tsum_eq]

def catStep (r : ℝ) (f : Test) : Test := fun i j =>
  (1-2*rate r)*f i j + rate r*f (i+1) j + rate r*f i (j+1)

theorem rate_est (hr : 0 ≤ r) (hu : r ≤ 1/3) :
    r ≤ rate r ∧ 2 * rate r ≤ 1 ∧ rate r ≤ r + r^2/2 := by
  have hh : 0 < 1 - r^2 := by nlinarith
  unfold rate
  refine ⟨(le_div_iff₀ hh).mpr ?_,?_,(div_le_iff₀ hh).mpr ?_⟩
  · nlinarith [pow_nonneg hr 3]
  · rw [← mul_div_assoc, div_le_iff₀ hh]
    nlinarith
  · have h : 0 ≤ r^2 * (1 - 2*r - r^2) := mul_nonneg (sq_nonneg _) (by nlinarith)
    nlinarith

theorem first_three (hr : 0 ≤ r) (hf : Bounded f) (i j : ℕ) :
    exp (-(2*r)) * f i j + (r * exp (-(2*r))) * f (i+1) j +
      (r * exp (-(2*r))) * f i (j+1) ≤ poisStep r f i j := by
  have h := (integrable_test hr hf i j).sum_le_tsum
    {(0,0),(1,0),(0,1)} (fun z _ => mul_nonneg (joint_nn hr z) (hf _ _).1)
  change _ ≤ poisStep r f i j at h
  simp [joint,mass] at h
  rw [show -(2*r) = -r + -r by ring,exp_add]
  linarith only [h]

theorem one_sided (hr : 0 ≤ r) (hu : r ≤ 1/3) (hf : Bounded f) (i j : ℕ) :
    catStep r f i j - poisStep r f i j ≤ 5*r^2 := by
  obtain ⟨ha,_,hb⟩ := rate_est hr hu
  have l := Real.add_one_le_exp (-(2*r))
  have lo : 1-2*rate r ≤ exp (-(2*r)) := by linarith
  have hi : 0 ≤ rate r - r * exp (-(2*r)) := by
    have e := Real.exp_le_one_iff.mpr (by linarith : -(2*r) ≤ 0)
    nlinarith
  unfold catStep
  linarith only [first_three hr hf i j,
    mul_le_mul_of_nonneg_right lo (hf i j).1,
    mul_le_of_le_one_right hi (hf (i+1) j).2, mul_le_of_le_one_right hi (hf i (j+1)).2,
    mul_le_mul_of_nonneg_left l hr,hb]

theorem local_error (hr : 0 ≤ r) (hu : r ≤ 1/3) (hf : Bounded f) (i j : ℕ) :
    |catStep r f i j - poisStep r f i j| ≤ 5*r^2 := by
  refine abs_sub_le_iff.mpr ⟨one_sided hr hu hf i j,?_⟩
  have b : Bounded (fun a b => 1 - f a b) :=
    fun a b => ⟨sub_nonneg.mpr (hf a b).2,sub_le_self _ (hf a b).1⟩
  have h := one_sided hr hu b i j
  rw [complement hr hf] at h
  unfold catStep at *
  linarith only [h]

def iterate (k : ℝ → Test → Test) (l : List ℝ) (g : Test) : Test :=
  l.foldr k g

theorem iter_bounded {l : List ℝ} (h : Good l) (hf : Bounded f) :
    Bounded (iterate poisStep l f) := by
  induction l with
  | nil => exact hf
  | cons r l ih =>
    exact pois_bounded (h r (by simp)).1 (ih (fun x hx => h x (by simp [hx])))

theorem cat_lip {f g : Test} {d : ℝ} (hr : 0 ≤ r) (hu : r ≤ 1/3)
    (h : ∀ i j, |f i j - g i j| ≤ d) (i j : ℕ) :
    |catStep r f i j - catStep r g i j| ≤ d := by
  obtain ⟨ha,hb,_⟩ := rate_est hr hu
  have one : 0 ≤ 1-2*rate r := by linarith
  have two := hr.trans ha
  unfold catStep
  apply abs_sub_le_iff.mpr
  constructor
  · linarith only [mul_le_mul_of_nonneg_left (abs_sub_le_iff.mp (h i j)).1 one,
      mul_le_mul_of_nonneg_left (abs_sub_le_iff.mp (h (i+1) j)).1 two,
      mul_le_mul_of_nonneg_left (abs_sub_le_iff.mp (h i (j+1))).1 two]
  · linarith only [mul_le_mul_of_nonneg_left (abs_sub_le_iff.mp (h i j)).2 one,
      mul_le_mul_of_nonneg_left (abs_sub_le_iff.mp (h (i+1) j)).2 two,
      mul_le_mul_of_nonneg_left (abs_sub_le_iff.mp (h i (j+1))).2 two]

/-- Marked Poisson approximation for any test taking values in [0,1]. -/
theorem poisson_comparison {l : List ℝ} (h : Good l) (hf : Bounded f) :
    ∀ i j, |iterate catStep l f i j - iterate poisStep l f i j| ≤ 5 * sq l := by
  induction l with
  | nil => simp [iterate, sq]
  | cons r l ih =>
    intro i j
    obtain ⟨hr,hu⟩ := h r (by simp)
    have hl : Good l := fun x hx => h x (by simp [hx])
    have b := cat_lip hr hu (ih hl) i j
    have c := local_error hr hu (iter_bounded hl hf) i j
    exact (abs_sub_le _ (catStep r (iterate poisStep l f) i j) _).trans
      ((add_le_add b c).trans (by simp [sq]; linarith))

def baseWeight (r : ℝ) := (1-r^2)*(1-r)
def floorMass (l : List ℝ) := (l.map baseWeight).prod
def flagMean (l : List ℝ) := (l.map fun r => 1 + rate r).prod

theorem factor_est (hr : 0 ≤ r) (hu : r ≤ 1/3) :
    0 ≤ baseWeight r ∧ baseWeight r ≤ exp (-r) ∧
    exp (-r)*(1 + rate r) ≤ 1 ∧ 1 - 2*r^2 ≤ baseWeight r * (1 + rate r) := by
  have den : 0 < 1-r^2 := by nlinarith
  obtain ⟨_,_,h⟩ := rate_est hr hu
  refine ⟨mul_nonneg den.le (by linarith),?_,?_,?_⟩
  · unfold baseWeight
    nlinarith [Real.add_one_le_exp (-r),mul_nonneg (sq_nonneg r) (show 0 ≤ 1-r by linarith)]
  · rw [Real.exp_neg,inv_mul_le_iff₀ (exp_pos r),mul_one]
    linarith [Real.quadratic_le_exp_of_nonneg hr]
  · unfold baseWeight rate
    field_simp
    nlinarith [pow_nonneg hr 3]

theorem mass_est {l : List ℝ} (h : Good l) :
    0 ≤ floorMass l ∧ floorMass l ≤ exp (-l.sum) ∧ 0 ≤ flagMean l ∧
    exp (-l.sum) * flagMean l ≤ 1 ∧ 1 - 2*sq l ≤ floorMass l * flagMean l := by
  induction l with
  | nil => norm_num [floorMass,flagMean,sq]
  | cons r l ih =>
    obtain ⟨hr,hu⟩ := h r (by simp)
    obtain ⟨b,c,d,e⟩ := factor_est hr hu
    obtain ⟨B,C,D,E,F⟩ := ih (fun x hx => h x (by simp [hx]))
    have u : 0 ≤ 1 + rate r := by linarith [(rate_est hr hu).1]
    have v : floorMass l * flagMean l ≤ 1 := (mul_le_mul_of_nonneg_right C D).trans E
    simp only [show floorMass (r::l) = baseWeight r * floorMass l by simp [floorMass],
      show flagMean (r::l) = (1+rate r) * flagMean l by simp [flagMean],
      show sq (r::l) = r^2 + sq l by simp [sq],List.sum_cons,neg_add,exp_add]
    refine ⟨mul_nonneg b B,mul_le_mul c C B (exp_pos _).le,mul_nonneg u D,?_,?_⟩
    · rw [mul_mul_mul_comm]
      exact (mul_le_of_le_one_left (mul_nonneg (exp_pos _).le D) d).trans E
    · rw [mul_mul_mul_comm]
      linarith only [F,mul_le_mul_of_nonneg_right e (mul_nonneg B D),
        mul_le_mul_of_nonneg_left v (sq_nonneg r)]

def flag (i j : ℕ) : ℝ := (2^i + 2^j) / 2
def test (l : List ℝ) : Test := fun i j => min 1 (exp (-l.sum) * flag i j)

theorem flag_mean (l : List ℝ) (i j : ℕ) :
    iterate catStep l flag i j = flagMean l * flag i j := by
  induction l generalizing i j with
  | nil => simp [flagMean,iterate]
  | cons r l ih =>
    change catStep r (iterate catStep l flag) i j = _
    rw [show flagMean (r::l) = (1+rate r)*flagMean l by simp [flagMean]]
    simp only [catStep,ih,flag,pow_succ]
    ring

theorem overlap_bound {X : Type*} [Fintype X] (μ F H : X → ℝ) {b c d : ℝ}
    (w : ∀ x, 0 ≤ μ x) (u : ∀ x, 0 ≤ H x)
    (m : ∑ x, μ x * F x = 1) (hb : ∀ x, b * H x ≤ F x) (c0 : b ≤ c)
    (mc : c * (∑ x, μ x * H x) ≤ 1) (mb : 1-d ≤ b * (∑ x, μ x * H x)) :
    |(∑ x, μ x * min 1 (F x)) - ∑ x, μ x * min 1 (c*H x)| ≤ d := by
  have aux (G : X → ℝ) (mg : ∑ x, μ x * G x ≤ 1) (hg : ∀ x, b * H x ≤ G x) :
      (∑ x, μ x * min 1 (b * H x)) ≤ (∑ x, μ x * min 1 (G x)) ∧
      (∑ x, μ x * min 1 (G x)) ≤ (∑ x, μ x * min 1 (b * H x)) + d := by
    constructor
    · exact Finset.sum_le_sum fun x _ => mul_le_mul_of_nonneg_left (min_le_min_left _ (hg x)) (w x)
    · have he : (∑ x, μ x * min 1 (G x)) + b * (∑ x, μ x * H x) ≤
          (∑ x, μ x * min 1 (b * H x)) + ∑ x, μ x * G x := by
        rw [Finset.mul_sum,← Finset.sum_add_distrib,← Finset.sum_add_distrib]
        apply Finset.sum_le_sum
        intro x _
        rw [show b * (μ x * H x) = μ x * (b * H x) by ring,← mul_add,← mul_add]
        apply mul_le_mul_of_nonneg_left _ (w x)
        rcases le_total (b*H x) 1 with a|a
        · rw [min_eq_right a]
          linarith [min_le_right (1:ℝ) (G x)]
        · rw [min_eq_left a,min_eq_left (a.trans (hg x))]
          exact add_le_add_right (hg x) 1
      linarith
  have mc' : ∑ x, μ x * (c * H x) ≤ 1 := by
    rw [Finset.mul_sum] at mc
    simpa only [mul_left_comm c] using mc
  obtain ⟨a,b'⟩ := aux F m.le hb
  obtain ⟨g,k⟩ := aux _ mc' (fun x => mul_le_mul_of_nonneg_right c0 (u x))
  exact abs_sub_le_iff.mpr ⟨by linarith,by linarith⟩

/-- Independent pairs of Poisson increments of means r, summed over the list.
The real argument of the test is the total of the means. -/
def profile (l : List ℝ) : ℝ := 1 - iterate poisStep l (test l) 0 0

theorem overlap_tv {X : Type*} [Fintype X] {μ F : X → ℝ} (w : ∀ x, 0 ≤ μ x)
    (hμ : ∑ x, μ x = 1) (m : ∑ x, μ x * F x = 1) :
    (∑ x, |μ x * F x - μ x|) / 2 = 1 - ∑ x, μ x * min 1 (F x) := by
  have e (x : X) : |μ x * F x - μ x| = μ x * F x + μ x - 2 * (μ x * min 1 (F x)) := by
    rcases le_total 1 (F x) with h|h
    · rw [min_eq_left h,abs_of_nonneg (sub_nonneg.mpr (le_mul_of_one_le_right (w x) h))]
      ring
    · rw [min_eq_right h,abs_of_nonpos (sub_nonpos.mpr (mul_le_of_le_one_right (w x) h))]
      ring
  simp_rw [e]
  rw [Finset.sum_sub_distrib,Finset.sum_add_distrib,← Finset.mul_sum,m,hμ]
  ring

/-- The finite three-step comparison. The hypotheses isolate precisely the
arithmetic inputs: a probability density, two counts of mutually exclusive
marks with their independent categorical law, and a pointwise lower bound.
The conclusion is a TV bound with explicit independent Poisson increments. -/
theorem three_profile {X : Type*} [Fintype X] {μ F : X → ℝ} {l : List ℝ}
    (K L : X → ℕ) (h : Good l) (w : ∀ x, 0 ≤ μ x) (hμ : ∑ x, μ x = 1)
    (m : ∑ x, μ x * F x = 1)
    (law : ∀ g : Test, ∑ x, μ x * g (K x) (L x) = iterate catStep l g 0 0)
    (dom : ∀ x, floorMass l * flag (K x) (L x) ≤ F x) :
    |(∑ x, |μ x * F x - μ x|) / 2 - profile l| ≤ 7 * sq l := by
  obtain ⟨_,b,_,c,d⟩ := mass_est h
  have ef : (∑ x, μ x * flag (K x) (L x)) = flagMean l := by
    rw [law,flag_mean]
    norm_num [flag]
  rw [← ef] at c d
  have e := overlap_bound μ F (fun x => flag (K x) (L x)) w
    (fun x => by unfold flag; positivity) m dom b c d
  change |(∑ x, μ x * min 1 (F x)) - ∑ x, μ x * test l (K x) (L x)| ≤ 2 * sq l at e
  rw [law] at e
  have t : Bounded (test l) := by
    intro i j
    unfold test flag
    exact ⟨le_min zero_le_one (by positivity),min_le_left _ _⟩
  have v := poisson_comparison h t 0 0
  rw [overlap_tv w hμ m,profile,sub_sub_sub_cancel_left,abs_sub_comm]
  exact (abs_sub_le _ (iterate catStep l (test l) 0 0) _).trans ((add_le_add e v).trans (by linarith))
end FareyProfile
#print axioms FareyProfile.poisson_comparison
#print axioms FareyProfile.three_profile
