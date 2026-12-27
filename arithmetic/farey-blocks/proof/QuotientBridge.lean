import Counts
import Paired
import FareyCRT
import Bounds

/-! # From the oriented product model to the finite Farey transition matrix -/

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk PairedSite
open scoped Fin.CommRing

variable {n : ℕ} [NeZero n]

def signedVertex (z : Vertex n × Bool) : Primitive n :=
  ⟨CRT.twist z.2 z.1.val, by
    have h := ((canon_iff _).mp z.1.property).1
    unfold CRT.twist
    split
    · exact h
    exact unimod_neg h⟩

def vertexSheets (hn : 2 < n) : Vertex n × Bool ≃ Primitive n :=
  Equiv.ofBijective signedVertex (by
    constructor
    · intro x y h
      have e : CRT.twist x.2 x.1.val = CRT.twist y.2 y.1.val := congrArg Subtype.val h
      obtain ⟨h₁,h₂⟩ := CRT.twist_inj hn e
      exact Prod.ext h₁ h₂
    · intro x
      let v : Vertex n := ⟨rep x.val, rep_canon x.property⟩
      rcases CRT.rep_or x.val with h|h
      · exact ⟨(v,true),Subtype.ext h.symm⟩
      exact ⟨(v,false),Subtype.ext h.symm⟩)

theorem vertexSheets_flip (hn : 2 < n) (z : Vertex n × Bool) :
    (vertexSheets hn (flipBit z)).val = -(vertexSheets hn z).val := by
  change CRT.twist (!z.2) z.1.val = -CRT.twist z.2 z.1.val
  cases h : z.2 <;> simp [CRT.twist]

theorem transition_three (hn : 2 < n) (y : Vertex n) :
    (step n ^ 3) (base n) y =
      (orientedCount y.val.1 y.val.2 : ℝ)/(n:ℝ)^3 +
      (orientedCount (-y.val.1) (-y.val.2) : ℝ)/(n:ℝ)^3 := by
  rw [step,smul_pow,Matrix.smul_apply,smul_eq_mul,inv_pow,
    real_power,three_kernel hn,Nat.cast_add]
  ring

def transferSheets (hn : 2 < n) (S : List PairedSite) (E : Primitive n ≃ (group S).X) :
    (group S).X ≃ Vertex n × Bool :=
  ((vertexSheets hn).trans E).symm

theorem transfer_flip (hn : 2 < n) (S : List PairedSite) (E : Primitive n ≃ (group S).X)
    (flip : ∀ x, (E.symm (globalSign S (E x))).val = -x.val)
    (x : (group S).X) :
    transferSheets hn S E (globalSign S x) = flipBit (transferSheets hn S E x) := by
  obtain ⟨z,rfl⟩ := (transferSheets hn S E).symm.surjective x
  rw [Equiv.apply_symm_apply]
  apply (transferSheets hn S E).symm.injective
  rw [Equiv.symm_apply_apply]
  apply E.symm.injective
  change E.symm (globalSign S (E (vertexSheets hn z))) =
    E.symm (E (vertexSheets hn (flipBit z)))
  rw [E.symm_apply_apply]
  exact Subtype.ext ((flip _).trans (vertexSheets_flip hn z).symm)


/-- A CRT identification preserving the global sign, oriented word counts
and stationary law transports the product profile to the actual walk. -/
theorem transferred (hn : 2 < n) (S : List PairedSite) (_hne : S ≠ [])
    (E : Primitive n ≃ (group S).X)
    (flip : ∀ x, (E.symm (globalSign S (E x))).val = -x.val)
    (stat : ∀ x, (group S).μ (E x) = 1/(Fintype.card (Primitive n):ℝ))
    (law : ∀ x, (group S).oriented true (E x) =
      (orientedCount x.val.1 x.val.2 : ℝ)/(n:ℝ)^3) :
    |tv (fun y => (step n ^ 3) (base n) y) (fun _ => 1/(Fintype.card (Vertex n):ℝ)) -
      profile ((S.map PairedSite.site).map Site.r)| ≤ 7 * sq ((S.map PairedSite.site).map Site.r) := by
  let e := transferSheets hn S E
  let π := fun x => (e x).1
  have hπ : ∀ x, π x = (e x).1 := fun _ => rfl
  have hσ := transfer_flip hn S E flip
  have o (x : (group S).X) :
      (group S).oriented true (globalSign S x) = (group S).oriented false x :=
    congrArg₂ (· * ·) (global_stat S x) (global_flip S x)
  have h := quotient_profile (S.map PairedSite.site) e π (globalSign S) hπ hσ
    (global_stat S) o
  have a : push π ((group S).oriented true) = (fun y => (step n ^ 3) (base n) y) := by
    funext y
    rw [pair_sum e π hπ, transition_three hn]
    change (group S).oriented true (E (vertexSheets hn (y,true))) +
      (group S).oriented true (E (vertexSheets hn (y,false))) = _
    rw [law,law]
    rfl
  have b : push π (group S).μ = (fun _ => 1/(Fintype.card (Vertex n):ℝ)) := by
    funext y
    rw [pair_sum e π hπ]
    change (group S).μ (E (vertexSheets hn (y,true))) +
      (group S).μ (E (vertexSheets hn (y,false))) = _
    rw [stat,stat,← Fintype.card_congr (vertexSheets hn),Fintype.card_prod,
      Fintype.card_bool,Nat.cast_mul,Nat.cast_ofNat]
    simp only [div_eq_mul_inv,mul_inv]
    ring
  rw [← a,← b]
  exact h

end FareyProfile
#print axioms FareyProfile.transferred
