import Isolate

namespace Radon343
open Spatial
open Submodule

def omitKey (i : Key) : Prop := i.2.1 ≠ 0 ∧ i.2.2.1 ≠ 0 ∧ i.2.2.2 = 6
instance instOmitKey (i : Key) : Decidable (omitKey i) := by unfold omitKey; infer_instance
abbrev Kept := {i : Key // ¬omitKey i}
def retained (i : Kept) := energy i.val

def omitEquiv : {i : Key // omitKey i} ≃ Dir × {l : Fin 7 // l ≠ 0} × {b : Fin 3 // b ≠ 0} where
  toFun i := (i.val.1, ⟨i.val.2.1,i.property.1⟩, ⟨i.val.2.2.1,i.property.2.1⟩)
  invFun p := ⟨(p.1,p.2.1.val,p.2.2.val,6),p.2.1.property,p.2.2.property,rfl⟩
  left_inv := by
    rintro ⟨⟨d,l,b,j⟩,hl,hb,hj⟩
    change j=6 at hj
    subst j
    rfl
  right_inv := by intro p; rfl

theorem card_all : Fintype.card Key = 8232 := by
  simp [Key,Dir]

theorem card_omit : Fintype.card {i : Key // omitKey i} = 672 := by
  rw [Fintype.card_congr omitEquiv]
  have c7 : Fintype.card {l : Fin 7 // l ≠ 0} = 6 := by decide
  have c3 : Fintype.card {b : Fin 3 // b ≠ 0} = 2 := by decide
  simp [Fintype.card_prod,c7,c3,Dir]

theorem card_kept : Fintype.card Kept = 7560 := by
  rw [Fintype.card_subtype_compl omitKey, card_all, card_omit]

theorem independent : LinearIndependent ℝ retained := by
  rw [Fintype.linearIndependent_iff]
  intro g hg
  let c : Key → ℝ := fun i => if h : ¬omitKey i then g ⟨i,h⟩ else 0
  have no (i : Key) (h : omitKey i) : c i = 0 := by simp [c,h]
  have rel : ∑ i, c i • energy i = 0 := by
    rw [← Fintype.sum_subtype_add_sum_subtype (fun i => ¬omitKey i)]
    have eq : ∑ i : Kept, c i.val • energy i.val = ∑ i, g i • retained i :=
      Finset.sum_congr rfl fun i _ => by simp [c,i.property,retained]
    rw [eq, hg, zero_add]
    exact Finset.sum_eq_zero fun i _ => by rw [no _ (not_not.mp i.property),zero_smul]
  obtain ⟨same,hr,hc⟩ := necessary rel
  have inner (d l b) (hl : l ≠ (0 : Fin 7)) (hb : b ≠ (0 : Fin 3)) :
      c (d,l,b,0) = 0 := (same d l b 6).symm.trans (no _ ⟨hl,hb,rfl⟩)
  have cols (d l b) (hb : b ≠ (0 : Fin 3)) : c (d,l,b,0) = 0 := by
    by_cases hl : l = 0
    · subst l
      have e := hc d b
      rw [Fintype.sum_eq_single 0 (fun i hi => inner d i b hi hb)] at e
      exact e
    exact inner d l b hl hb
  have all (i : Key) : c i = 0 := by
    rcases i with ⟨d,l,b,j⟩
    rw [same]
    by_cases hb : b = 0
    · subst b
      have e := hr d l
      rw [Fintype.sum_eq_single 0 (fun i hi => cols d l i hi)] at e
      exact e
    exact cols d l b hb
  intro i
  simpa [c,i.property] using all i.val

theorem retained_rank : Module.finrank ℝ (span ℝ (Set.range retained)) = 7560 := by
  rw [finrank_span_eq_card independent,card_kept]

/-- Even arbitrary scalar measurements require at least 7560 entries
    when all 8232 outputs are decoded by fixed real linear combinations. -/
theorem minimum {n : ℕ} (feature : Fin n → I → ℝ)
    (decoding : ∀ i, energy i ∈ span ℝ (Set.range feature)) :
    7560 ≤ n := by
  have h : span ℝ (Set.range retained) ≤ span ℝ (Set.range feature) := by
    refine span_le.mpr ?_
    rintro _ ⟨i,rfl⟩
    exact decoding i.val
  rw [← retained_rank]
  have := Module.Finite.span_of_finite ℝ (Set.finite_range feature)
  apply (Submodule.finrank_mono h).trans
  simpa [Set.finrank] using (finrank_range_le_card (R := ℝ) feature)
end Radon343
