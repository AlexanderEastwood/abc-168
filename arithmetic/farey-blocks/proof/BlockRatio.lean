import BlockWeights

/-!
At each prime above 11 the normalized flat mass is at most one tenth.
The excess in the first moment therefore takes at most one tenth of the
available increase from dividing the score by the block density floor.
-/
noncomputable section
namespace FareyProfile

theorem block_floor_lt {R : ℕ} (hr : 1 < R) : floorDensity R < 1 := by
  have hp := Nat.minFac_prime (show R ≠ 1 by omega)
  have hm : R.minFac ∈ R.primeFactors :=
    Nat.mem_primeFactors.mpr ⟨hp,Nat.minFac_dvd R,by omega⟩
  have hpos : 0 < R.minFac := hp.pos
  have ha : 0 < alpha R := by
    unfold alpha
    exact lt_of_lt_of_le (by positivity : 0 < 1/(R.minFac:ℝ))
      (Finset.single_le_sum (f := fun p : ℕ => 1/(p:ℝ)) (fun _ _ => by positivity) hm)
  exact (floor_bounds R).2.trans_lt (Real.exp_lt_one_iff.mpr (neg_neg_of_pos ha))

private theorem local_ratio {p : ℕ} (hp : 11 < p) :
    (unitMass p + flatMass p * flatRatio p) / (unitMass p + flatMass p) ≤
      1 + (1 / baseWeight (1/(p:ℝ)) - 1) / 10 ∧
    1 ≤ 1 / baseWeight (1/(p:ℝ)) := by
  have h5 : 5 ≤ p := by omega
  obtain ⟨hu,hv,hw⟩ := sparse_weights h5
  have hx : (12:ℝ) ≤ p := by exact_mod_cast (show 12 ≤ p by omega)
  have h1 : 0 < (p:ℝ)-1 := by linarith
  have h2 : 0 < (p:ℝ)+1 := by positivity
  have hvu : 9 * flatMass p ≤ unitMass p := by
    rw [flatMass,unitMass,show (p:ℝ)^2-1 = ((p:ℝ)-1)*((p:ℝ)+1) by ring]
    field_simp
    nlinarith
  have hb : 0 < baseWeight (1/(p:ℝ)) :=
    lt_of_lt_of_le (by norm_num) (power_bounds (show 2 < p by omega)).2.2.2
  have he : flatRatio p ≤ 1 / baseWeight (1/(p:ℝ)) := by
    rw [le_div_iff₀ hb,flat_floor h5]
    exact sub_le_self _ (sq_nonneg _)
  refine ⟨?_,hw.trans he⟩
  calc
    _ ≤ 1 + (flatRatio p - 1) / 10 := by
      rw [div_le_iff₀ (add_pos hu hv)]
      nlinarith only [mul_nonneg (sub_nonneg.mpr hvu) (sub_nonneg.mpr hw)]
    _ ≤ _ := by linarith only [he]

theorem block_ratio {R : ℕ} (hr : 0 < R) (ho : Odd R) (pr : ∀ q ∈ R.primeFactors, 11 < q) :
    diagMoment R / diagMass R ≤ 1 + (1 / floorDensity R - 1) / 10 := by
  refine odd_induction (P := fun n => (∀ q ∈ n.primeFactors, 11 < q) →
    diagMoment n / diagMass n ≤ 1 + (1 / floorDensity n - 1) / 10) ?_ ?_ R hr ho pr
  · intro _
    simp [diagMoment,diagMass,floorDensity]
  intro p e m hp _ he hm _ hc ih ht
  rw [Nat.primeFactors_mul (pow_ne_zero e hp.ne_zero) hm.ne',
    Nat.primeFactors_pow p he.ne',hp.primeFactors,Finset.singleton_union] at ht
  have hl := ht p (Finset.mem_insert_self _ _)
  have ht' (q) (hq : q ∈ m.primeFactors) := ht q (Finset.mem_insert_of_mem hq)
  have ht5 (q) (hq : q ∈ m.primeFactors) : 5 ≤ q := by have := ht' q hq; omega
  obtain ⟨hlocal,hx⟩ := local_ratio hl
  have hy : 1 ≤ 1 / floorDensity m := by
    rw [le_div_iff₀ (floor_bounds m).1,one_mul]
    have ha : 0 ≤ alpha m := Finset.sum_nonneg fun _ _ => by positivity
    exact (floor_bounds m).2.trans (Real.exp_le_one_iff.mpr (neg_nonpos.mpr ha))
  rw [diagMoment_mul hp he hm hc,diagMass_mul hp he hm hc,
    floorDensity_mul hp he hm ((Nat.coprime_pow_left_iff he p m).mp hc),← div_mul_div_comm]
  refine (mul_le_mul hlocal (ih ht')
    (div_pos (diagMoment_pos ht5) (diagMass_pos ht5)).le (by linarith only [hx])).trans ?_
  rw [show 1 / (baseWeight (1/(p:ℝ)) * floorDensity m) =
      (1 / baseWeight (1/(p:ℝ))) * (1 / floorDensity m) by rw [div_mul_div_comm,one_mul]]
  nlinarith only [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]

end FareyProfile
#print axioms FareyProfile.block_floor_lt
#print axioms FareyProfile.block_ratio
