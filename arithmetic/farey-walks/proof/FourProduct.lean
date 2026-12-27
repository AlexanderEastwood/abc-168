import FourProjection
import FourCRT
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Fourth Finset
open scoped Fin.CommRing
variable {l m n : ℕ} [NeZero l] [NeZero m] [NeZero n]

theorem fourNegCRT (c : l.Coprime m) (x : Primitive (l*m)) :
    primitiveCRT c (primitiveNeg x) =
      (primitiveNeg (primitiveCRT c x).1,primitiveNeg (primitiveCRT c x).2) := by
  have eq := primitiveCRT_val c (primitiveNeg x)
  change _ = pairCRT c (-x.val) at eq
  rw [pairCRT_neg,← primitiveCRT_val] at eq
  exact Prod.ext (Subtype.ext (congrArg Prod.fst eq)) (Subtype.ext (congrArg Prod.snd eq))

theorem statCRT (c : l.Coprime m) :
    uniformWeight (l*m) = uniformWeight l * uniformWeight m := by
  unfold uniformWeight
  rw [Fintype.card_congr (primitiveCRT c),Fintype.card_prod,Nat.cast_mul]
  ring

theorem stat_sum (n : ℕ) [NeZero n] :
    (∑ _ : Primitive n, uniformWeight n) = 1 := by
  have : Nonempty (Primitive n) := ⟨wordColumn ![0,0,0]⟩
  simp only [uniformWeight,sum_const,card_univ,nsmul_eq_mul]
  field_simp

def stay (p : ℕ) : ℝ := 1-loss (1/(p:ℝ))
def moved (p : ℕ) : ℝ := 1-3*(1/(p:ℝ))^2+2*(1/(p:ℝ))^3

def Witness (n : ℕ) [NeZero n] (u v b : ℝ) : Prop :=
  tv (fourMass (n:=n)) (fun _ => uniformWeight n) ≤ b ∧
  ∃ g : Primitive n → Prop, ∃ _dg : DecidablePred g,
    (∀ z, g (primitiveNeg z) ↔ g z) ∧
    Fourth.mass (fun _ => uniformWeight n) g = u ∧ Fourth.mass fourMass g = v

theorem mass_join {X Y Z : Type} [Fintype X] [Fintype Y] [Fintype Z]
    (E : X ≃ Y × Z) (a : X → ℝ) (b : Y → ℝ) (d : Z → ℝ)
    (g : Y → Prop) (h : Z → Prop) [DecidablePred g] [DecidablePred h]
    (eq : ∀ z, a z = b (E z).1 * d (E z).2) :
    Fourth.mass a (fun z => g (E z).1 ∧ h (E z).2) = Fourth.mass b g * Fourth.mass d h := by
  unfold Fourth.mass
  rw [← Equiv.sum_comp E.symm,Fintype.sum_prod_type,Finset.sum_mul]
  apply sum_congr rfl
  intro y _
  rw [Finset.mul_sum]
  apply sum_congr rfl
  intro z _
  rw [eq]
  by_cases hy : g y <;> by_cases hz : h z <;> simp [hy,hz]

theorem witness_join (c : l.Coprime m) {s t r u v b : ℝ}
    (a : Witness l s t r) (d : Witness m u v b) :
    Witness (l*m) (s*u) (t*v) (r+b) := by
  obtain ⟨al,g,dg,hg,ug,vg⟩ := a
  obtain ⟨ad,h,dh,hh,uh,vh⟩ := d
  let E := primitiveCRT c
  constructor
  · have h1 : (fourMass (n:=l*m)) ∘ E.symm = Walk.joint fourMass fourMass := by
      funext z
      simp only [Function.comp_apply,fourCRT c,show primitiveCRT c = E from rfl,
        Equiv.apply_symm_apply,Walk.joint]
    rw [← tv_reindex E.symm,h1]
    change tv (Walk.joint fourMass fourMass) (fun _ => uniformWeight (l*m)) ≤ _
    rw [statCRT c]
    exact (tv_product fourMass (fun _ => uniformWeight l) fourMass
      (fun _ => uniformWeight m) (fun _ => by unfold uniformWeight; positivity)
      (stat_sum l) (fun _ => by unfold fourMass; positivity) (four_sum m)).trans (add_le_add al ad)
  · let : DecidablePred g := dg
    let : DecidablePred h := dh
    refine ⟨fun z => g (E z).1 ∧ h (E z).2, inferInstance, ?_, ?_, ?_⟩
    · intro z
      simp [E,fourNegCRT,hg,hh]
    · rw [← ug,← uh]
      exact mass_join E _ _ _ g h (fun _ => statCRT c)
    · rw [← vg,← vh]
      exact mass_join E _ _ _ g h (fourCRT c)
end FareyProfile
#print axioms FareyProfile.fourCRT
#print axioms FareyProfile.witness_join
