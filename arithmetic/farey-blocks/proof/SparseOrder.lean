import SparseTransfer

/-! The folded kernel preserves the sign of a nonnegative diagonal.
Strict positivity of the ordinary atom at each prime preserves a strict
inequality at the identity. A local affine majorant handles the opposite
sign when the kernel is continuous at the identity and bounded above. -/
noncomputable section
namespace FareyProfile
open Filter Topology

def foldPrime (p : ℕ) (H : ℝ → ℝ → ℝ) (x y : ℝ) :=
  unitMass p * H x y + flatMass p * H (flatRatio p*x) (flatRatio p*y)

theorem noMarks.scale {H : ℝ → ℝ → ℝ} (hf : noMarks H)
    {a b : ℝ} (ha : 1 ≤ a) (hb : 1 ≤ b) :
    noMarks (fun x y => H (a*x) (b*y)) := by
  intro x y h
  apply hf
  rcases h with ⟨hx,hy⟩ | ⟨hy,hx⟩
  · exact Or.inl ⟨hx.trans (le_mul_of_one_le_left (by linarith) ha),one_le_mul_of_one_le_of_one_le hb hy⟩
  · exact Or.inr ⟨hy.trans (le_mul_of_one_le_left (by linarith) hb),one_le_mul_of_one_le_of_one_le ha hx⟩

theorem fold_no_marks {p : ℕ} (h5 : 5 ≤ p) {H : ℝ → ℝ → ℝ} (hf : noMarks H) :
    noMarks (foldPrime p H) := by
  intro x y h
  have hw := (sparse_weights h5).2.2
  have h' : H (flatRatio p*x) (flatRatio p*y) = 0 := hf.scale hw hw x y h
  simp [foldPrime,hf x y h,h']

private theorem sign_order {n : ℕ} [NeZero n] (ho : Odd n)
    (ht : ∀ p ∈ n.primeFactors, 5 ≤ p) (H : ℝ → ℝ → ℝ) (hf : noMarks H)
    (hd : ∀ t : ℝ, 1 ≤ t → 0 ≤ H t t) :
    0 ≤ signAvg n H ∧ (0 < H 1 1 → 0 < signAvg n H) := by
  refine @odd_induction (fun m => ∀ [NeZero m], (∀ p ∈ m.primeFactors, 5 ≤ p) →
    ∀ G : ℝ → ℝ → ℝ, noMarks G → (∀ t : ℝ, 1 ≤ t → 0 ≤ G t t) →
    0 ≤ signAvg m G ∧ (0 < G 1 1 → 0 < signAvg m G)) ?_ ?_
    n (NeZero.pos n) ho _ ht H hf hd
  · intro _ _ G _ hg
    rw [sign_one]
    exact ⟨hg 1 le_rfl,id⟩
  intro p e m hp _ he hm hom hc ih _ hpr G hg hdiag
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero m := ⟨hm.ne'⟩
  rw [Nat.primeFactors_mul (pow_ne_zero e hp.ne_zero) hm.ne',
    Nat.primeFactors_pow p he.ne',hp.primeFactors,Finset.singleton_union] at hpr
  have h5 := hpr p (Finset.mem_insert_self _ _)
  obtain ⟨hu,hv,hw⟩ := sparse_weights h5
  have hv' (t : ℝ) (ht' : 1 ≤ t) : 0 ≤ flatMass p * G (flatRatio p*t) (flatRatio p*t) :=
    mul_nonneg hv.le (hdiag _ (one_le_mul_of_one_le_of_one_le hw ht'))
  have hw' (t : ℝ) (ht' : 1 ≤ t) : 0 ≤ foldPrime p G t t :=
    add_nonneg (mul_nonneg hu.le (hdiag _ ht')) (hv' _ ht')
  have h := ih (fun q hq => hpr q (Finset.mem_insert_of_mem hq))
    (foldPrime p G) (fold_no_marks h5 hg) hw'
  rw [sign_sparse hp h5 he hom hc G hg]
  exact ⟨h.1,fun h1 => h.2 (add_pos_of_pos_of_nonneg (mul_pos hu h1) (hv' _ le_rfl))⟩

theorem sign_nonneg {n : ℕ} [NeZero n] (ho : Odd n)
    (ht : ∀ p ∈ n.primeFactors, 5 ≤ p) (H : ℝ → ℝ → ℝ) (hf : noMarks H)
    (hd : ∀ t : ℝ, 1 ≤ t → 0 ≤ H t t) : 0 ≤ signAvg n H :=
  (sign_order ho ht H hf hd).1

theorem sign_strict {n : ℕ} [NeZero n] (ho : Odd n)
    (ht : ∀ p ∈ n.primeFactors, 5 ≤ p) (H : ℝ → ℝ → ℝ) (hf : noMarks H)
    (hd : ∀ t : ℝ, 1 ≤ t → 0 ≤ H t t) (h1 : 0 < H 1 1) : 0 < signAvg n H :=
  (sign_order ho ht H hf hd).2 h1

theorem local_affine_upper {K : ℝ → ℝ → ℝ} {z₀ M : ℝ}
    (hc : ContinuousAt (Function.uncurry K) (z₀,1)) (hneg : K z₀ 1 < 0)
    (hbound : ∀ᶠ z in 𝓝 z₀, ∀ t : ℝ, 1 ≤ t → K z t ≤ M) :
    ∃ A B : ℝ, 0 < A ∧ A < B ∧ ∀ᶠ z in 𝓝 z₀, ∀ t : ℝ, 1 ≤ t → K z t ≤ A*t-B := by
  let ε := -(K z₀ 1)/2
  have hε : 0 < ε := by unfold ε; linarith
  obtain ⟨δ,hδ,hclose⟩ := Metric.continuousAt_iff.mp hc ε hε
  let A := (|M|+ε)/δ
  have ha : 0 < A := by unfold A; positivity
  have hnear : ∀ᶠ z in 𝓝 z₀, dist z z₀ < δ :=
    Metric.eventually_nhds_iff.mpr ⟨δ,hδ,fun _ hz => hz⟩
  refine ⟨A,A+ε,ha,by linarith,?_⟩
  filter_upwards [hnear,hbound] with z hz hM
  intro t ht
  by_cases h : t-1 < δ
  · have htt : dist t 1 < δ := by rw [Real.dist_eq,abs_of_nonneg (sub_nonneg.mpr ht)]; exact h
    have hc' : dist (K z t) (K z₀ 1) < ε :=
      hclose (x:=(z,t)) (by rw [Prod.dist_eq]; exact max_lt hz htt)
    rw [Real.dist_eq] at hc'
    have hk : K z t ≤ -ε := by
      have hlt := (abs_lt.mp hc').2
      unfold ε at *
      linarith only [hlt]
    linarith only [hk,le_mul_of_one_le_right ha.le ht]
  · have hA : |M|+ε ≤ A*(t-1) := by
      rw [← show A*δ = |M|+ε from div_mul_cancel₀ _ hδ.ne']
      exact mul_le_mul_of_nonneg_left (le_of_not_gt h) ha.le
    linarith only [hM t ht,le_abs_self M,hA]

end FareyProfile
#print axioms FareyProfile.noMarks.scale
#print axioms FareyProfile.fold_no_marks
#print axioms FareyProfile.sign_nonneg
#print axioms FareyProfile.sign_strict
#print axioms FareyProfile.local_affine_upper
