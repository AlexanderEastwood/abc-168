import Counts
import Gram
import Original

/-!
Exact real rank and smallest fixed linear decoder for every odd prime power.
The same result holds on the much smaller domain of zero-one images.
-/
namespace PPR
open Matrix Finset
variable {p r s : ℕ} [NeZero p]

theorem gram_rank (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s) :
    (rows p r s * (rows p r s)ᵀ).rank = target p r s :=
  layer_rank ho hs _ (gram_entry hp ho hs)

theorem energy_rank (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s) :
    Module.finrank ℝ (Submodule.span ℝ (Set.range (energy (p:=p) (r:=r) (s:=s)))) =
      target p r s :=
  (real_span_rank p r s).trans (gram_rank hp ho hs)

theorem nullity (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s) :
    Module.finrank ℝ (LinearMap.ker (Fintype.linearCombination ℝ
        (energy (p:=p) (r:=r) (s:=s)))) =
      directions p (r+s)*lags p s - target p r s := by
  have he := (Fintype.linearCombination ℝ (energy (p:=p) (r:=r) (s:=s))).finrank_range_add_finrank_ker
  rw [Fintype.range_linearCombination,energy_rank hp ho hs,Module.finrank_pi,count_key p r hs] at he
  omega

private theorem self_entry (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (i : Key p r s) :
    (rows p r s * (rows p r s)ᵀ) i i = (p:ℝ)^(r+s)*6 := by
  obtain ⟨e,he,hc,hg⟩ := gram_entry hp ho hs i i
  have := (hc s (mem_Icc.mpr ⟨hs,le_rfl⟩)).mp (agree_refl _ _)
  have eq : e = s := by omega
  rw [hg,eq,level,ite_eq_right (show s ≠ 0 by omega),ite_eq_left (agree_refl _ _)]
  ring
theorem distinct_rows (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s) :
    Function.Injective (row (p:=p) (r:=r) (s:=s)) := by
  intro i j hij
  obtain ⟨e,he,hc,hg⟩ := gram_entry hp ho hs i j
  have h : (p:ℝ)^(r+s)*6 = level r e i.2 j.2 := by
    rw [← self_entry hp ho hs i,←hg]
    simp only [mul_apply,transpose_apply,rows,of_apply,hij]
  have h1 : (1:ℝ)<p := by exact_mod_cast (by omega : 1 < p)
  have h0 : 0 < (p:ℝ)^(r+s) := by positivity
  unfold level at h
  split at h
  · linarith
  have hv : e = s := by
    by_contra hx
    have lt := pow_lt_pow_right₀ h1 (by omega : r+e < r+s)
    have ht : 0 < (p:ℝ)^(r+e) := by positivity
    split at h <;> linarith
  subst e
  have h' : agree s i.2 j.2 := by
    by_contra hn
    rw [ite_eq_right hn] at h
    linarith
  exact Prod.ext ((agree_top hs _ _).mp
    ((hc s (mem_Icc.mpr ⟨hs,le_rfl⟩)).mpr le_rfl)) ((agree_top hs _ _).mp h')
theorem distinct_binary (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s) :
    Function.Injective (binaryEnergy (p:=p) (r:=r) (s:=s)) := by
  intro i j he
  apply distinct_rows hp ho hs
  apply sub_eq_zero.mp
  apply recover_binary
  · intro z
    simp only [Pi.sub_apply,row_even]
  intro x
  rw [map_sub,←expansion,←expansion,Pi.sub_apply,sub_eq_zero]
  exact congrFun he x

theorem original_count (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (c : (RingN p r s)ˣ) :
    (Set.range (original c)).ncard = directions p (r+s) * lags p s := by
  rw [original_range hp ho hs]
  have hinj : Function.Injective (energy (p:=p) (r:=r) (s:=s)) := by
    intro i j h
    exact distinct_binary hp ho hs (funext fun x => congrFun h x.val)
  rw [Set.ncard_range_of_injective hinj,Nat.card_eq_fintype_card,count_key p r hs]
/-- Least number of arbitrary real features needed by a fixed linear decoder. -/
theorem real_minimum (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (c : (RingN p r s)ˣ) :
    IsLeast {n | FeatureFit (original c) n} (target p r s) := by
  classical
  let _ : Fintype (Primitive p r s) := Fintype.ofFinite _
  have h := feature_minimum (original c)
  rw [original_range hp ho hs,energy_rank hp ho hs] at h
  exact h

def onBinary (c : (RingN p r s)ˣ) (v : Primitive p r s) (x : Binary p r s) :=
  original c v x.val

theorem binary_minimum (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (c : (RingN p r s)ˣ) :
    IsLeast {n | FeatureFit (onBinary c) n} (target p r s) := by
  classical
  let _ : Fintype (Primitive p r s) := Fintype.ofFinite _
  have hr : Set.range (onBinary c) = Set.range (binaryEnergy (p:=p) (r:=r) (s:=s)) := by
    let restrict (f : Image p r s → ℝ) (x : Binary p r s) := f x.val
    have e := congrArg (Set.image restrict) (original_range hp ho hs c)
    rw [← Set.range_comp,← Set.range_comp] at e
    exact e
  have h := feature_minimum (onBinary c)
  rw [hr,binary_span_rank,gram_rank hp ho hs] at h
  exact h
end PPR
