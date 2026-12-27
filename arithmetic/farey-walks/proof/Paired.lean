import ProductProfile

/-! # Global sign quotient of products of locally paired sites -/

noncomputable section
namespace FareyProfile

structure PairedSite where
  site : Site
  σ : site.X → site.X
  inv : Function.Involutive σ
  free : ∀ x, σ x ≠ x
  stat : ∀ x, site.μ (σ x) = site.μ x
  flip : ∀ x, site.D true (σ x) = site.D false x

end FareyProfile

namespace FareyProfile
open FareyMoment.Walk
open scoped Classical

namespace PairedSite

def group (S : List PairedSite) := product (S.map PairedSite.site)

def globalSign : (S : List PairedSite) → (group S).X → (group S).X
  | [] => id
  | s :: ss => fun x => (s.σ x.1, globalSign ss x.2)

theorem global_inv (S : List PairedSite) : Function.Involutive (globalSign S) := by
  induction S with
  | nil => exact fun _ => rfl
  | cons s ss ih =>
    intro x
    change (s.σ (s.σ x.1), globalSign ss (globalSign ss x.2)) = x
    rw [s.inv x.1,ih x.2]
    rfl

theorem global_free (S : List PairedSite) (hne : S ≠ []) :
    ∀ x, globalSign S x ≠ x := by
  cases S with
  | nil => exact False.elim (hne rfl)
  | cons s ss =>
    intro x h
    exact s.free x.1 (congrArg Prod.fst h)

theorem global_stat (S : List PairedSite) :
    ∀ x, (group S).μ (globalSign S x) = (group S).μ x := by
  induction S with
  | nil => exact fun _ => rfl
  | cons s ss ih =>
    intro x
    change s.site.μ (s.σ x.1) * (group ss).μ (globalSign ss x.2) =
      s.site.μ x.1 * (group ss).μ x.2
    exact congrArg₂ (· * ·) (s.stat x.1) (ih x.2)

theorem global_flip (S : List PairedSite) :
    ∀ x, (group S).D true (globalSign S x) = (group S).D false x := by
  induction S with
  | nil => exact fun _ => rfl
  | cons s ss ih =>
    intro x
    change s.site.D true (s.σ x.1) * (group ss).D true (globalSign ss x.2) =
      s.site.D false x.1 * (group ss).D false x.2
    exact congrArg₂ (· * ·) (s.flip x.1) (ih x.2)

end PairedSite

namespace Transversal

variable {X : Type*} [Fintype X]

def tag (σ : X → X) (x : X) : Bool :=
  decide (Fintype.equivFin X x < Fintype.equivFin X (σ x))

abbrev Rep (σ : X → X) := {x // tag σ x = true}

variable (σ : X → X) (inv : Function.Involutive σ) (free : ∀ x, σ x ≠ x)
include inv free

theorem tag_flip (x : X) : tag σ (σ x) = !(tag σ x) := by
  have ne := (Fintype.equivFin X).injective.ne (free x)
  unfold tag
  rw [inv x]
  rcases lt_or_gt_of_ne ne with h|h
  · simp [h,not_lt_of_ge h.le]
  · simp [h,not_lt_of_ge h.le]

def rep (inv : Function.Involutive σ) (free : ∀ x, σ x ≠ x) (x : X) : Rep σ :=
  if h : tag σ x then ⟨x,h⟩ else ⟨σ x,by simp [tag_flip σ inv free,h]⟩

theorem rep_flip (x : X) :
    rep σ inv free (σ x) = rep σ inv free x := by
  apply Subtype.ext
  cases h : tag σ x <;> simp [rep,tag_flip σ inv free,h,inv x]

theorem rep_self (x : Rep σ) : rep σ inv free x.val = x := by
  apply Subtype.ext
  simp [rep,x.property]


def splitSigns (inv : Function.Involutive σ) (free : ∀ x, σ x ≠ x) :
    X ≃ Rep σ × Bool where
  toFun x := (rep σ inv free x, tag σ x)
  invFun z := if z.2 then z.1.val else σ z.1.val
  left_inv x := by
    cases h : tag σ x <;> simp [rep,h,inv x]
  right_inv z := by
    rcases z with ⟨x,b⟩
    cases b <;> simp [rep_flip σ inv free,rep_self σ inv free,
      tag_flip σ inv free,x.property]

theorem split_flip (x : X) :
    splitSigns σ inv free (σ x) = flipBit (splitSigns σ inv free x) := by
  change (rep σ inv free (σ x),tag σ (σ x)) = (rep σ inv free x, !(tag σ x))
  rw [rep_flip σ inv free,tag_flip σ inv free]

/-- The projection identifies exactly the two elements of each orbit. -/
theorem rep_iff (x y : X) : rep σ inv free x = rep σ inv free y ↔ x = y ∨ x = σ y := by
  constructor
  · intro h
    by_cases htag : tag σ x = tag σ y
    · left
      apply (splitSigns σ inv free).injective
      exact Prod.ext h htag
    right
    apply (splitSigns σ inv free).injective
    rw [split_flip σ inv free]
    have ne : tag σ x = !(tag σ y) := by
      cases hx : tag σ x <;> cases hy : tag σ y <;> simp_all
    exact Prod.ext h ne
  · rintro (rfl|rfl)
    · rfl
    exact rep_flip σ inv free y

end Transversal

open PairedSite

abbrev Orbit (S : List PairedSite) := Transversal.Rep (globalSign S)

def project (S : List PairedSite) (hne : S ≠ []) : (group S).X → Orbit S :=
  Transversal.rep (globalSign S) (global_inv S) (global_free S hne)

theorem project_iff (S : List PairedSite) (hne : S ≠ []) (x y : (group S).X) :
    project S hne x = project S hne y ↔ x = y ∨ x = globalSign S y :=
  Transversal.rep_iff _ _ _ x y

/-- All local arithmetic inputs are bundled in the paired sites. The only
additional assumption is that at least one site occurs. The sign reversal
acts simultaneously, so this is a single two-element quotient. -/
theorem paired_profile (S : List PairedSite) (hne : S ≠ []) :
    let l := (S.map PairedSite.site).map Site.r
    |tv (push (project S hne) ((group S).oriented true))
        (push (project S hne) (group S).μ) - profile l| ≤ 7 * sq l := by
  exact quotient_profile (S.map PairedSite.site)
    (Transversal.splitSigns (globalSign S) (global_inv S) (global_free S hne))
    (project S hne) (globalSign S) (fun _ => rfl)
    (Transversal.split_flip (globalSign S) (global_inv S) (global_free S hne))
    (global_stat S) (fun x => congrArg₂ (· * ·) (global_stat S x) (global_flip S x))

end FareyProfile

#print axioms FareyProfile.project_iff
#print axioms FareyProfile.paired_profile
