import Profile
import Orbits

/-! # From oriented local factors to the third-step Poisson profile

A site contains its stationary law, the two oriented densities, and the
local marked events. Products multiply each orientation separately. The
average is taken once, after forming the full product.
-/

noncomputable section
namespace FareyProfile
open Finset

structure Site where
  X : Type
  [fin : Fintype X]
  r : ℝ
  range : 0 ≤ r ∧ r ≤ 1/3
  μ : X → ℝ
  nn : ∀ x, 0 ≤ μ x
  prob : ∑ x, μ x = 1
  D : Bool → X → ℝ
  norm : ∀ b, ∑ x, μ x * D b x = 1
  mark : Bool → X → Bool
  disj : ∀ x, mark true x = true → mark false x = false
  hit : ∀ b, ∑ x, (if mark b x then μ x else 0) = rate r
  low : ∀ b x, baseWeight r * (1 + if mark b x then 1 else 0) ≤ D b x

attribute [instance] Site.fin

def Site.inc (s : Site) (b : Bool) (x : s.X) : ℕ := if s.mark b x then 1 else 0

theorem Site.eval (s : Site) (f : Test) (i j : ℕ) :
    (∑ x, s.μ x * f (i+s.inc true x) (j+s.inc false x)) =
      catStep s.r f i j := by
  have step (x : s.X) : s.μ x * f (i+s.inc true x) (j+s.inc false x) =
      s.μ x * f i j + (if s.mark true x then s.μ x else 0)*(f (i+1) j - f i j)
      + (if s.mark false x then s.μ x else 0)*(f i (j+1) - f i j) := by
    cases h : s.mark true x with
    | true => simp [inc,h,s.disj x h]; ring
    | false => cases k : s.mark false x <;> simp [inc,h,k]; ring
  simp_rw [step]
  rw [sum_add_distrib,sum_add_distrib,← sum_mul,← sum_mul,← sum_mul,s.prob,s.hit,s.hit]
  unfold catStep
  ring

theorem Site.dom (s : Site) (b : Bool) (x : s.X) :
    baseWeight s.r * 2 ^ (s.inc b x) ≤ s.D b x := by
  have h := s.low b x
  cases k : s.mark b x <;> norm_num [inc,k] at h ⊢ <;> exact h

structure Block (l : List ℝ) where
  X : Type
  [fin : Fintype X]
  good : Good l
  μ : X → ℝ
  nn : ∀ x, 0 ≤ μ x
  prob : ∑ x, μ x = 1
  D : Bool → X → ℝ
  norm : ∀ b, ∑ x, μ x * D b x = 1
  count : Bool → X → ℕ
  law : ∀ (g : Test) (i j : ℕ),
    (∑ x, μ x * g (i+count true x) (j+count false x)) = iterate catStep l g i j
  dom : ∀ b x, floorMass l * 2 ^ (count b x) ≤ D b x

attribute [instance] Block.fin

def emptyBlock : Block [] where
  X := Unit
  good := by simp [Good]
  μ _ := 1
  nn _ := zero_le_one
  prob := by simp
  D _ _ := 1
  norm _ := by simp
  count _ _ := 0
  law _ _ _ := by simp [iterate]
  dom _ _ := by simp [floorMass]

variable {l : List ℝ}

def prepend (s : Site) (t : Block l) : Block (s.r :: l) where
  X := s.X × t.X
  good := by
    intro r hr
    rcases List.mem_cons.mp hr with h | h
    · subst r
      exact s.range
    exact t.good _ h
  μ z := s.μ z.1 * t.μ z.2
  nn z := mul_nonneg (s.nn z.1) (t.nn z.2)
  prob := by simp only [Fintype.sum_prod_type,← mul_sum,t.prob,mul_one,s.prob]
  D b z := s.D b z.1 * t.D b z.2
  norm b := by
    rw [Fintype.sum_prod_type]
    simp only [mul_mul_mul_comm (s.μ _) (t.μ _) (s.D b _) (t.D b _),
      ← mul_sum,t.norm,mul_one,s.norm]
  count b z := s.inc b z.1 + t.count b z.2
  law g i j := by
    rw [Fintype.sum_prod_type]
    simp only [← Nat.add_assoc,mul_assoc,← mul_sum,t.law]
    exact s.eval _ i j
  dom b z := by
    rw [show floorMass (s.r :: l) = baseWeight s.r * floorMass l by simp [floorMass],
      pow_add,mul_mul_mul_comm]
    have e := (factor_est s.range.1 s.range.2).1
    have f := (mass_est t.good).1
    exact mul_le_mul (s.dom b _) (t.dom b _) (by positivity)
      (le_trans (by positivity) (s.dom b _))

def product : (S : List Site) → Block (S.map Site.r)
  | [] => emptyBlock
  | s::ss => prepend s (product ss)


def Block.oriented (t : Block l) (b : Bool) (x : t.X) := t.μ x * t.D b x

def Block.average (t : Block l) (x : t.X) :=
  (t.oriented true x + t.oriented false x)/2

theorem product_oriented (s : Site) (ss : List Site) (b : Bool)
    (x : s.X) (y : (product ss).X) :
    (product (s::ss)).oriented b (x,y) =
      (s.μ x * s.D b x) * (product ss).oriented b y := by
  change (s.μ x * (product ss).μ y) * (s.D b x * (product ss).D b y) = _
  unfold Block.oriented
  ring

open FareyMoment.Walk

/-- The only inputs are the individual site laws and their local conditions. -/
theorem product_profile (S : List Site) :
    |tv (product S).average (product S).μ - profile (S.map Site.r)| ≤
      7 * sq (S.map Site.r) := by
  let t := product S
  let F := fun x => (t.D true x + t.D false x)/2
  have m : ∑ x, t.μ x * F x = 1 := by
    simp only [F,← mul_div_assoc,mul_add,← sum_div,sum_add_distrib,t.norm]
    norm_num
  have law (f : Test) :
      (∑ x, t.μ x * f (t.count true x) (t.count false x)) =
        iterate catStep (S.map Site.r) f 0 0 := by
    simpa only [zero_add] using t.law f 0 0
  have dom (x : t.X) :
      floorMass (S.map Site.r) * flag (t.count true x) (t.count false x) ≤ F x := by
    unfold flag
    dsimp [F]
    rw [← mul_div_assoc,mul_add]
    exact div_le_div_of_nonneg_right (add_le_add (t.dom true x) (t.dom false x))
      (by norm_num)
  have av : t.average = fun x => t.μ x * F x := by
    funext x
    simp only [Block.average,Block.oriented,F,mul_add,← mul_div_assoc]
  change |tv t.average t.μ - _| ≤ _
  rw [av]
  exact three_profile (t.count true) (t.count false) t.good t.nn t.prob m law dom

/-- If reversing the single global sign interchanges the two full laws and
preserves the product stationary law, the same estimate holds downstairs. -/
theorem quotient_profile (S : List Site) {Y : Type*} [Fintype Y] [DecidableEq Y]
    (e : (product S).X ≃ Y × Bool) (π : (product S).X → Y)
    (σ : (product S).X → (product S).X)
    (hπ : ∀ x, π x = (e x).1) (hσ : ∀ x, e (σ x) = flipBit (e x))
    (stat : ∀ x, (product S).μ (σ x) = (product S).μ x)
    (flip : ∀ x, (product S).oriented true (σ x) = (product S).oriented false x) :
    |tv (push π ((product S).oriented true)) (push π (product S).μ) -
        profile (S.map Site.r)| ≤ 7 * sq (S.map Site.r) := by
  have a : symmetrize σ ((product S).oriented true) = (product S).average := by
    funext x
    rw [symmetrize,flip]
    rfl
  have b : symmetrize σ (product S).μ = (product S).μ := by
    funext x
    rw [symmetrize,stat]
    ring
  rw [tv_orbits e π σ hπ hσ,a,b]
  exact product_profile S

end FareyProfile
#print axioms FareyProfile.product_profile
#print axioms FareyProfile.quotient_profile
