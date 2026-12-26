import Recursive
import KeepCount
import Closed

/-!
Transfer the concrete raw-score basis and relation count back to the original
fixed-lag family. The index of a repeated query is its unique normalized key.
-/
namespace PPR
open Submodule
open scoped Classical
variable {p r s : ℕ} [NeZero p]

private theorem energy_injective (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s) :
    Function.Injective (energy (p:=p) (r:=r) (s:=s)) := by
  intro i j h
  exact distinct_binary hp ho hs (funext fun x => congrFun h x.val)

theorem unique_key (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (c : (RingN p r s)ˣ) (v : Primitive p r s) :
    ∃! i : Key p r s, energy i = original c v := by
  have h : original c v ∈ Set.range (original c) := ⟨v,rfl⟩
  rw [original_range hp ho hs] at h
  obtain ⟨i,hi⟩ := h
  exact ⟨i,hi, fun _ hj => energy_injective hp ho hs (hj.trans hi.symm)⟩

noncomputable def indexOfNormal (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (c : (RingN p r s)ˣ) (v : Primitive p r s) : Key p r s :=
  (unique_key hp ho hs c v).exists.choose

theorem index_spec (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (c : (RingN p r s)ˣ) (v : Primitive p r s) :
    energy (indexOfNormal hp ho hs c v) = original c v :=
  (unique_key hp ho hs c v).exists.choose_spec

theorem selected (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s) (c : (RingN p r s)ˣ) :
    let S := Set.range (retained (p:=p) (r:=r) (s:=s))
    S ⊆ Set.range (original c) ∧ S.ncard = target p r s ∧
    Set.range (original c) ⊆ span ℤ S ∧
    ∀ v, original c v ∈ S ↔ keep (indexOfNormal hp ho hs c v) := by
  intro S
  refine ⟨?_,?_,?_,?_⟩
  · rw [original_range hp ho hs c]
    rintro _ ⟨i,rfl⟩
    exact ⟨i.val,rfl⟩
  · have inj : Function.Injective (retained (p:=p) (r:=r) (s:=s)) := by
      intro i j h
      exact Subtype.ext (energy_injective hp ho hs h)
    exact (Set.ncard_range_of_injective inj).trans
      (Nat.card_eq_fintype_card.trans (count_retained hp ho hs))
  · rw [original_range hp ho hs c]
    rintro _ ⟨i,rfl⟩
    exact integer_span hp ho hs i
  intro v
  rw [← index_spec hp ho hs c v]
  constructor
  · rintro ⟨i,hi⟩
    have h : i.val = indexOfNormal hp ho hs c v := energy_injective hp ho hs hi
    rw [←h]
    exact i.property
  intro h
  exact ⟨⟨_,h⟩,rfl⟩
/-- Kernel dimension on the subtype of distinct original functions. -/
noncomputable def originalNullity (c : (RingN p r s)ˣ) : ℕ :=
  Module.finrank ℝ (LinearMap.ker (Fintype.linearCombination ℝ
    (fun f : Set.range (original c) => f.val)))

theorem original_nullity (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (c : (RingN p r s)ˣ) :
    originalNullity c = directions p (r+s)*lags p s - target p r s := by
  let v := fun f : Set.range (original c) => f.val
  have eq : Set.range v = Set.range (original c) := by
    ext f
    constructor
    · rintro ⟨i,rfl⟩
      exact i.property
    exact fun h => ⟨⟨_,h⟩,rfl⟩
  have hc : Fintype.card (Set.range (original c)) = directions p (r+s)*lags p s := by
    exact (Set.fintypeCard_eq_ncard _).trans (original_count hp ho hs c)
  have he := (Fintype.linearCombination ℝ v).finrank_range_add_finrank_ker
  rw [Fintype.range_linearCombination,eq.trans (original_range hp ho hs c),energy_rank hp ho hs,
    Module.finrank_pi,hc] at he
  change Module.finrank ℝ (LinearMap.ker (Fintype.linearCombination ℝ v)) = _
  omega

theorem original_cap (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (c : (RingN p r s)ˣ) :
    (p+1)*originalNullity c < (Set.range (original c)).ncard := by
  rw [original_nullity hp ho hs, original_count hp ho hs]
  exact saving_cap hp ho hs

end PPR
