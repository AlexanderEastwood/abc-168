import FourNecessary
import PoissonLimitExistence
import PoissonNecessary
import Convergence

/-! Short-time limits for actual words. Bundling a level with its domain
conditions supplies the nonzero instance at every index. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Filter Topology

abbrev Level := {n : ℕ // 2 < n ∧ Odd n}
instance (x : Level) : NeZero x.val := ⟨(Nat.zero_lt_of_lt x.property.1).ne'⟩

def D (x : Level) (t : ℕ) : ℝ := distance x.val t

theorem any_start {n : ℕ} [NeZero n] (i : Vertex n) (t : ℕ) :
    tv (fun y => (step n ^ t) i y) (fun _ => 1/(Fintype.card (Vertex n):ℝ)) =
      distance n t := by
  obtain ⟨e,he,h⟩ := transitive i
  have preserve (k : ℕ) (u v : Vertex n) :
      (step n ^ k) (e u) (e v) = (step n ^ k) u v := by
    induction k generalizing u v with
    | zero => simp [Matrix.one_apply]
    | succ k ih =>
      rw [pow_succ,Matrix.mul_apply,Matrix.mul_apply,← Equiv.sum_comp e]
      simp only [ih]
      simp only [step,Matrix.smul_apply,realA,Matrix.of_apply,h]
  rw [← tv_reindex e, ← he]
  simp only [Function.comp_def,preserve,distance]

theorem word_distance (x : Level) (f : Frame x.val) (t : ℕ) :
    tv (wordMass f t) (fun _ => 1/(Fintype.card (Vertex x.val):ℝ)) = D x t := by
  rw [show wordMass f t = fun y => (step x.val ^ t) f.vertex y from
    funext (word_law x.property.1 f t)]
  exact any_start _ _

theorem four_sharp {x : ℕ → Level}
    (hp : Tendsto (fun i => (x i).val.minFac) atTop atTop) :
    Tendsto (fun i => D (x i) 4 / beta (x i).val) atTop (𝓝 1) := by
  have hn (i : ℕ) := (x i).property.1
  exact fourth_ratio_limit (n:=fun i => (x i).val) (d:=fun i => D (x i) 4) hn
    ((beta_iff_minFac hn).mpr hp) (fun i => odd_farey_four_error (hn i) (x i).property.2)

def Jump (x : ℕ → Level) : Prop :=
  Tendsto (fun i => D (x i) 3) atTop (𝓝 1) ∧
  Tendsto (fun i => D (x i) 4) atTop (𝓝 0)

def Growth (x : ℕ → Level) : Prop :=
  Tendsto (fun i => (x i).val.minFac) atTop atTop ∧
  Tendsto (fun i => alpha (x i).val) atTop atTop

theorem transition {x : ℕ → Level} (h : Growth x) : Jump x := by
  have hn (i : ℕ) := (x i).property.1
  have hb := (beta_iff_minFac (n:=fun i => (x i).val) hn).mpr h.1
  exact ⟨three_limit h.2 hb (fun i => odd_farey_three (hn i) (x i).property.2),
    squeeze_zero (fun _ => tv_nonneg _ _) (fun i => (odd_farey_four (hn i) (x i).property.2).2) hb⟩

theorem realized : ∃ x : ℕ → Level, Growth x ∧ Jump x := by
  obtain ⟨n,hn,ha,hb⟩ := transition_sequence
  let x : ℕ → Level := fun i => ⟨n i,hn i⟩
  have g : Growth x := ⟨(beta_iff_minFac (n:=n) (fun i => (hn i).1)).mp hb,ha⟩
  exact ⟨x,g,transition g⟩

/-- Fourth-step mixing alone detects escape of the least prime. -/
theorem fourth_iff (x : ℕ → Level) :
    Tendsto (fun i => D (x i) 4) atTop (𝓝 0) ↔
    Tendsto (fun i => (x i).val.minFac) atTop atTop := by
  have hn (i : ℕ) := (x i).property.1
  constructor
  · intro h4
    apply tendsto_atTop.mpr
    intro k
    have hpos : 0 < (1/((k:ℝ)+1))^2 / 12 := by positivity
    filter_upwards [h4.eventually_lt_const hpos] with i hi
    by_contra! bad
    have hk : ((x i).val.minFac:ℝ) ≤ (k:ℝ) + 1 := by exact_mod_cast bad.le.trans (Nat.le_succ k)
    have h := one_div_le_one_div_of_le (by exact_mod_cast Nat.minFac_pos (x i).val) hk
    have hl := hn i
    have f := factor_floor hl (x i).property.2 (Nat.mem_primeFactors.mpr
      ⟨Nat.minFac_prime (by omega),Nat.minFac_dvd (x i).val,by omega⟩)
    exact hi.not_ge ((div_le_div_of_nonneg_right (pow_le_pow_left₀ (by positivity) h 2)
      (by norm_num : (0:ℝ) ≤ 12)).trans f)
  · intro ht
    exact squeeze_zero (fun _ => tv_nonneg _ _)
      (fun i => (odd_farey_four (hn i) (x i).property.2).2)
      ((beta_iff_minFac (n:=fun i => (x i).val) hn).mpr ht)

/-- Necessary and sufficient arithmetic conditions for the transition. -/
theorem transition_iff (x : ℕ → Level) : Jump x ↔ Growth x := by
  refine ⟨?_,transition⟩
  intro h
  have hp := (fourth_iff x).mp h.2
  have hb := (beta_iff_minFac (n:=fun i => (x i).val) (fun i => (x i).property.1)).mpr hp
  exact ⟨hp,three_necessary h.1 hb
    (fun i => odd_farey_three (x i).property.1 (x i).property.2)⟩

/-- Same criterion for the actual uniform word probabilities from arbitrary frames. -/
theorem digit_transition_iff (x : ℕ → Level) (f : ∀ i, Frame (x i).val) :
    (Tendsto (fun i => tv (wordMass (f i) 3)
       (fun _ => 1/(Fintype.card (Vertex (x i).val):ℝ))) atTop (𝓝 1) ∧
     Tendsto (fun i => tv (wordMass (f i) 4)
       (fun _ => 1/(Fintype.card (Vertex (x i).val):ℝ))) atTop (𝓝 0)) ↔
    (Tendsto (fun i => (x i).val.minFac) atTop atTop ∧
     Tendsto (fun i => alpha (x i).val) atTop atTop) := by
  simp_rw [word_distance]
  exact transition_iff x

end FareyProfile
#print axioms FareyProfile.any_start
#print axioms FareyProfile.word_distance
#print axioms FareyProfile.four_sharp
#print axioms FareyProfile.transition
#print axioms FareyProfile.realized
#print axioms FareyProfile.fourth_iff
#print axioms FareyProfile.transition_iff
#print axioms FareyProfile.digit_transition_iff
