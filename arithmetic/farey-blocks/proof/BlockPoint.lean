import BlockMoment

/-!
The sparse normalized average is an actual value of the diagonal
quotient. At each prime the ordinary and flat branches give a weighted
mean. Continuity realizes it at an intermediate positive scale.
-/
noncomputable section
namespace FareyProfile

private theorem mean_between {u v : ℝ} (hu : 0 < u) (hv : 0 < v) (x y : ℝ) :
    (u*x + v*y)/(u+v) ∈ Set.uIcc x y := by
  have h := add_pos hu hv
  rcases le_total x y with hxy | hyx
  · apply Set.mem_uIcc_of_le
    · apply (le_div_iff₀ h).mpr
      linarith only [mul_le_mul_of_nonneg_left hxy hv.le]
    · apply (div_le_iff₀ h).mpr
      linarith only [mul_le_mul_of_nonneg_left hxy hu.le]
  · apply Set.mem_uIcc_of_ge
    · apply (le_div_iff₀ h).mpr
      linarith only [mul_le_mul_of_nonneg_left hyx hu.le]
    · apply (div_le_iff₀ h).mpr
      linarith only [mul_le_mul_of_nonneg_left hyx hv.le]

private theorem fold_point {p : ℕ} (h5 : 5 ≤ p) (H : ℝ → ℝ → ℝ)
    (hc : Continuous (fun t : ℝ => H t t)) {t : ℝ} (ht : 1 ≤ t) :
    ∃ s ∈ Set.Icc t (flatRatio p*t),
      foldPrime p H t t / t / (unitMass p + flatMass p * flatRatio p) = H s s / s := by
  obtain ⟨hu,hv,hw⟩ := sparse_weights h5
  have ht' : 0 < t := zero_lt_one.trans_le ht
  have hw' : 0 < flatRatio p := zero_lt_one.trans_le hw
  have hi := Set.uIcc_of_le (le_mul_of_one_le_left ht'.le hw)
  have hc' : ContinuousOn (fun s : ℝ => H s s / s) (Set.uIcc t (flatRatio p*t)) := by
    rw [hi]
    exact hc.continuousOn.div continuousOn_id (fun _ hs => (ht'.trans_le hs.1).ne')
  have hm := mean_between hu (mul_pos hv hw') (H t t / t)
    (H (flatRatio p*t) (flatRatio p*t) / (flatRatio p*t))
  obtain ⟨s,hs,he⟩ := intermediate_value_uIcc hc' hm
  rw [hi] at hs
  refine ⟨s,hs,?_⟩
  dsimp only at he
  rw [he,foldPrime]
  congr 1
  field_simp

theorem sparse_point {n : ℕ} [NeZero n] (ho : Odd n)
    (ht : ∀ p ∈ n.primeFactors, 5 ≤ p) (H : ℝ → ℝ → ℝ) (hf : noMarks H)
    (hc : Continuous (fun t : ℝ => H t t)) :
    ∃ t : ℝ, 1 ≤ t ∧ t * floorDensity n ≤ 1 ∧ signAvg n H / diagMoment n = H t t / t := by
  refine @odd_induction (fun m => ∀ [NeZero m], (∀ p ∈ m.primeFactors, 5 ≤ p) →
    ∀ G : ℝ → ℝ → ℝ, noMarks G → Continuous (fun t : ℝ => G t t) →
    ∃ t : ℝ, 1 ≤ t ∧ t * floorDensity m ≤ 1 ∧ signAvg m G / diagMoment m = G t t / t)
    ?_ ?_ n (NeZero.pos n) ho _ ht H hf hc
  · intro _ _ G _ _
    exact ⟨1,le_rfl,by simp [floorDensity],by simp [sign_one,diagMoment]⟩
  intro p e m hp _ he hm hom hcop ih _ hpr G hg hcont
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero m := ⟨hm.ne'⟩
  rw [Nat.primeFactors_mul (pow_ne_zero e hp.ne_zero) hm.ne',
    Nat.primeFactors_pow p he.ne',hp.primeFactors,Finset.singleton_union] at hpr
  have h5 := hpr p (Finset.mem_insert_self _ _)
  have hfold : Continuous (fun t : ℝ => foldPrime p G t t) :=
    (continuous_const.mul hcont).add
      (continuous_const.mul (hcont.comp (continuous_const.mul continuous_id)))
  obtain ⟨t,ht',htf,hit⟩ := ih (fun q hq => hpr q (Finset.mem_insert_of_mem hq))
    (foldPrime p G) (fold_no_marks h5 hg) hfold
  obtain ⟨s,hs,heq⟩ := fold_point h5 G hcont ht'
  refine ⟨s,ht'.trans hs.1,?_,?_⟩
  · calc
      s * floorDensity (p^e*m) ≤ (flatRatio p*t) * floorDensity (p^e*m) :=
        mul_le_mul_of_nonneg_right hs.2 (floor_bounds _).1.le
      _ = (flatRatio p * baseWeight (1/(p:ℝ))) * (t * floorDensity m) := by
        rw [floorDensity_mul hp he hm ((Nat.coprime_pow_left_iff he p m).mp hcop)]
        ring
      _ ≤ 1 := by
        rw [flat_floor h5]
        exact (mul_le_of_le_one_left (mul_nonneg (zero_le_one.trans ht') (floor_bounds m).1.le)
          (sub_le_self _ (sq_nonneg _))).trans htf
  · rw [sign_sparse hp h5 he hom hcop G hg,diagMoment_mul hp he hm hcop,
      mul_comm _ (diagMoment m),div_mul_eq_div_div]
    exact (congrArg (fun a => a / (unitMass p + flatMass p * flatRatio p)) hit).trans heq

end FareyProfile
#print axioms FareyProfile.sparse_point
