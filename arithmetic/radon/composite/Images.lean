import Bank

/-!
# From cyclic energy measurements to the displacement rank

Every measurement is a quadratic form with an even displacement kernel.
One- and two-pixel images test injectivity on even kernels. A decoder may
use arbitrary real features but must recover the requested readings by
fixed linear combinations. No prime assumption is needed in this file.
-/
namespace CR
open Submodule
open scoped Matrix

abbrev Image (n : ℕ) := Grid n → ℝ
abbrev Binary (n : ℕ) := {x : Image n // ∀ z, x z = 0 ∨ x z = 1}

variable {n : ℕ} [NeZero n]

def bin (d : Normal n) (x : Image n) (t : ZMod n) : ℝ :=
  ∑ z, x z * hit (dot d.val z) t

def energy (h : ZMod n) (i : Normal n) (x : Image n) : ℝ :=
  ∑ t, (bin i x (t + h) - bin i x t)^2

def binaryEnergy (h : ZMod n) (i : Normal n) (x : Binary n) := energy h i x.val

def liftK : Image n →ₗ[ℝ] (Image n → ℝ) where
  toFun k x := ∑ z : Grid n, ∑ w : Grid n, x z * x w * k (z-w)
  map_add' := by intros; ext; simp only [Pi.add_apply, mul_add, Finset.sum_add_distrib]
  map_smul' := by
    intros a k
    ext x
    simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro z _
    apply Finset.sum_congr rfl
    intro w _
    ring

omit [NeZero n] in
private theorem proj_sub (d z w : Grid n) :
    dot d (z-w) = dot d z - dot d w := by
  simp only [dot,Prod.fst_sub,Prod.snd_sub]
  ring

private def kern (h a : ZMod n) : ℝ := 2*hit 0 a - hit h a - hit (-h) a

private def diffBin (h a t : ZMod n) := hit (a-h) t - hit a t

private theorem sample (a : ZMod n) (f : ZMod n → ℝ) : ∑ t, hit a t * f t = f a := by
  simp [hit, ite_mul]

private theorem diff_dot (h a b : ZMod n) :
    ∑ t, diffBin h a t * diffBin h b t = kern h (a-b) := by
  change (∑ t, (hit (a-h) t - hit a t) * diffBin h b t) = _
  simp only [sub_mul, Finset.sum_sub_distrib, sample]
  unfold diffBin kern hit
  simp only [show a-h = b-h ↔ a=b by simp, show a-h=b ↔ a-b=h by
        rw [sub_eq_iff_eq_add,sub_eq_iff_eq_add,add_comm],
      show a=b-h ↔ a-b = -h by rw [sub_eq_iff_eq_add,sub_eq_add_neg,add_comm],
      sub_eq_zero]
  ring

private theorem bin_diff (d : Normal n) (x : Image n) (h t : ZMod n) :
    bin d x (t+h) - bin d x t = ∑ z, x z * diffBin h (dot d.val z) t := by
  unfold bin
  rw [← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro z _
  simp only [diffBin, mul_sub, hit, eq_sub_iff_add_eq]

theorem energy_expansion (h : ZMod n) (i : Normal n) : energy h i = liftK ((kernels h).row i) := by
  funext x
  simp only [energy, bin_diff, sq, Finset.sum_mul, Finset.mul_sum]
  simp only [liftK, LinearMap.coe_mk, AddHom.coe_mk, Matrix.row, kernels, Matrix.of_apply, K]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro z _
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro w _
  rw [proj_sub]
  change _ = _ * kern h _
  rw [← diff_dot, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro t _
  ring

omit [NeZero n] in
theorem row_even (h : ZMod n) (i : Normal n) (z : Grid n) :
    (kernels h).row i (-z) = (kernels h).row i z := by
  have e (d : Grid n) : dot d (-z) = -dot d z := by
    simp only [dot,Prod.fst_neg,Prod.snd_neg]
    ring
  simp only [Matrix.row,kernels,Matrix.of_apply,K,hit,e,neg_eq_iff_eq_neg,neg_neg,neg_zero]
  ring

def spike (a : Grid n) : Image n := fun z => if z=a then 1 else 0

theorem recover_binary (k : Image n) (ev : ∀ z, k (-z) = k z)
    (h : ∀ x : Binary n, liftK k x.val = 0) : k = 0 := by
  have h1 : ∀ z, spike (0 : Grid n) z = 0 ∨ spike (0 : Grid n) z = 1 := by
    intro z
    unfold spike
    split <;> simp
  have h0 := h ⟨spike 0,h1⟩
  simp only [liftK, LinearMap.coe_mk, AddHom.coe_mk] at h0
  simp [spike, ite_mul, mul_ite] at h0
  funext a
  by_cases ha : a = 0
  · subst a
    exact h0
  have h2 : ∀ z, (spike a + spike 0 : Image n) z = 0 ∨ (spike a + spike 0 : Image n) z = 1 := by
    intro z
    by_cases hz : z = a
    · subst z
      simp [spike,ha]
    by_cases h0z : z = 0
    · subst z
      simp [spike,Ne.symm ha]
    · simp [spike,hz,h0z]
  have hu := h ⟨spike a + spike 0,h2⟩
  simp only [liftK, LinearMap.coe_mk, AddHom.coe_mk, Pi.add_apply] at hu
  simp [spike, add_mul, mul_add, Finset.sum_add_distrib, ite_mul, mul_ite, ev, h0] at hu
  simp only [Pi.zero_apply]
  linarith


/-- Restriction to any input domain containing all binary images preserves
    the kernel of a linear combination of these quadratic forms. -/
private theorem span_rank_aux (h : ZMod n) {X : Type} (v : Normal n → X → ℝ)
    (embed : X → Image n) (contains : ∀ x : Binary n, ∃ y, embed y = x.val)
    (hv : ∀ i x, v i x = energy h i (embed x)) :
    Module.finrank ℝ (span ℝ (Set.range v)) = (kernels h).rank := by
  have ker_eq : LinearMap.ker (Fintype.linearCombination ℝ v) =
      LinearMap.ker (Fintype.linearCombination ℝ (kernels h).row) := by
    ext g
    rw [LinearMap.mem_ker, LinearMap.mem_ker]
    let k := Fintype.linearCombination ℝ (kernels h).row g
    have hk : k = ∑ i, g i • (kernels h).row i := by
      exact Fintype.linearCombination_apply ℝ (kernels h).row g
    have ev : ∀ z, k (-z) = k z := by
      intro z
      simp only [hk, Finset.sum_apply, Pi.smul_apply, row_even]
    have he (x : X) : Fintype.linearCombination ℝ v g x = liftK k (embed x) := by
      simp only [Fintype.linearCombination_apply, hk, map_sum, map_smul, ← energy_expansion,
        Finset.sum_apply, Pi.smul_apply, hv]
    change _ ↔ k = 0
    constructor
    · intro h
      apply recover_binary k ev
      intro x
      obtain ⟨y,hy⟩ := contains x
      rw [←hy,←he,h]
      rfl
    · intro h
      funext x
      rw [he,h,map_zero]
      rfl
  have h₁ := (Fintype.linearCombination ℝ v).finrank_range_add_finrank_ker
  have h₂ := (Fintype.linearCombination ℝ (kernels h).row).finrank_range_add_finrank_ker
  rw [ker_eq,Fintype.range_linearCombination] at h₁
  rw [Fintype.range_linearCombination] at h₂
  rw [Matrix.rank_eq_finrank_span_row]
  exact Nat.add_right_cancel (h₁.trans h₂.symm)

theorem real_span_rank (h : ZMod n) :
    Module.finrank ℝ (span ℝ (Set.range (energy h))) =
    (kernels h).rank :=
  span_rank_aux h (energy h) id (fun x => ⟨x.val,rfl⟩) (fun _ _ => rfl)

theorem binary_span_rank (h : ZMod n) :
    Module.finrank ℝ (span ℝ (Set.range (binaryEnergy h))) =
    (kernels h).rank :=
  span_rank_aux h (binaryEnergy h) Subtype.val (fun x => ⟨x,rfl⟩) (fun _ _ => rfl)

/-- The features may be arbitrary functions. The decoder is fixed and linear. -/
def FeatureFit {X J : Type} (v : J → X → ℝ) (n : ℕ) : Prop :=
  ∃ F : Fin n → X → ℝ, ∀ i : J, ∃ a : Fin n → ℝ,
    ∀ x : X, v i x = ∑ k, a k * F k x

theorem feature_minimum {X J : Type} [Fintype J] (v : J → X → ℝ) :
    IsLeast {n : ℕ | FeatureFit v n} (Module.finrank ℝ (span ℝ (Set.range v))) := by
  have := Module.Finite.span_of_finite ℝ (Set.finite_range v)
  constructor
  · let V := span ℝ (Set.range v)
    let b := Module.finBasis ℝ V
    refine ⟨fun k => (b k).val, fun i => ?_⟩
    let z : V := ⟨v i,subset_span ⟨i,rfl⟩⟩
    refine ⟨fun k => b.repr z k, fun x => ?_⟩
    have h := congrArg (fun w : V => w.val x) (b.sum_repr z).symm
    simpa only [Submodule.coe_sum, Submodule.coe_smul_of_tower, Finset.sum_apply,
      Pi.smul_apply, smul_eq_mul] using h
  · rintro n ⟨F,hn⟩
    have h : span ℝ (Set.range v) ≤ span ℝ (Set.range F) := by
      refine span_le.mpr ?_
      rintro _ ⟨i,rfl⟩
      obtain ⟨a,ha⟩ := hn i
      rw [← Fintype.range_linearCombination]
      refine ⟨a,?_⟩
      funext x
      simpa only [Fintype.linearCombination_apply, Finset.sum_apply, Pi.smul_apply,
        smul_eq_mul] using (ha x).symm
    have := Module.Finite.span_of_finite ℝ (Set.finite_range F)
    apply (Submodule.finrank_mono h).trans
    simpa [Set.finrank] using (finrank_range_le_card (R := ℝ) F)

def Fits (h : ZMod n) := FeatureFit (energy h)
def FitsBinary (h : ZMod n) := FeatureFit (binaryEnergy h)

theorem optimal (h : ZMod n) :
    IsLeast {k : ℕ | Fits h k} (kernels h).rank := by
  rw [← real_span_rank]
  exact feature_minimum (energy h)

theorem binary_optimal (h : ZMod n) :
    IsLeast {k : ℕ | FitsBinary h k} (kernels h).rank := by
  rw [← binary_span_rank]
  exact feature_minimum (binaryEnergy h)

/-- Keep distinct original scores and decode every score by a fixed linear map. -/
def RawFit {X J : Type} (v : J → X → ℝ) (k : ℕ) : Prop :=
  ∃ keep : Fin k → J, Function.Injective keep ∧ ∀ i : J, ∃ a : Fin k → ℝ,
    ∀ x : X, v i x = ∑ j, a j * v (keep j) x

/-- A basis can be selected from the original indexed family. This result
does not prescribe how to choose it or control numerical conditioning. -/
theorem raw_minimum {X J : Type} [Fintype J] (v : J → X → ℝ) :
    IsLeast {k : ℕ | RawFit v k} (Module.finrank ℝ (span ℝ (Set.range v))) := by
  classical
  constructor
  · obtain ⟨κ,a,ha,hspan,hli⟩ := exists_linearIndependent' ℝ v
    let _ : Fintype κ := Fintype.ofInjective a ha
    have card : Fintype.card κ = Module.finrank ℝ (span ℝ (Set.range v)) := by
      rw [← hspan,finrank_span_eq_card hli]
    let e := (Fintype.equivFinOfCardEq card).symm
    refine ⟨a ∘ e,ha.comp e.injective,?_⟩
    intro i
    have h : v i ∈ (Fintype.linearCombination ℝ ((v ∘ a) ∘ e)).range := by
      rw [Fintype.range_linearCombination,e.surjective.range_comp,hspan]
      exact subset_span ⟨i,rfl⟩
    obtain ⟨b,hb⟩ := h
    refine ⟨b,fun x => ?_⟩
    simpa only [Fintype.linearCombination_apply,Finset.sum_apply,Pi.smul_apply,
      smul_eq_mul,Function.comp_apply] using congrFun hb.symm x
  · rintro k ⟨keep,_,h⟩
    exact (feature_minimum v).2 (show FeatureFit v k from ⟨v ∘ keep,h⟩)

theorem raw_optimal (h : ZMod n) :
    IsLeast {k : ℕ | RawFit (energy h) k} (kernels h).rank := by
  rw [← real_span_rank]
  exact raw_minimum (energy h)

theorem binary_raw_optimal (h : ZMod n) :
    IsLeast {k : ℕ | RawFit (binaryEnergy h) k} (kernels h).rank := by
  rw [← binary_span_rank]
  exact raw_minimum (binaryEnergy h)

end CR
