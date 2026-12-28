import PairBridge
import BlockStability

/-! Relate the profile to the true walk gap, and transfer strict
profile signs to nearby scores uniformly over sufficiently sparse tails. -/
noncomputable section
namespace FareyProfile.Vary
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset Filter Topology

variable (a : Pair)

instance (a : Pair) : NeZero a.p := ⟨a.hp.ne_zero⟩
instance (a : Pair) : NeZero a.q := ⟨a.hq.ne_zero⟩

theorem gap_as_distance (T : ℕ) [NeZero T] :
    gap a T = distance (3*a.p^7*a.q^6*T) 3 - distance (3*a.p^6*a.q^7*T) 3 := by
  rw [gap,walk3_eq,walk3_eq]

theorem difference {T : ℕ} [NeZero T] (ho : Odd T)
    (htail : ∀ r ∈ T.primeFactors, a.q < r) (hz : score a T ≤ 12) :
    gap a T = floorDensity (3*a.p^6*a.q^6*T)*(3/8) *
      signAvg T (core a (score a T)) := by
  have h5 := a.hp5
  have hpq := a.hpq
  have cop (r : ℕ) (hr : r.Prime) (hl : r ≤ a.q) : r.Coprime T :=
    hr.coprime_iff_not_dvd.mpr (fun h => hl.not_gt
      (htail r (Nat.mem_primeFactors.mpr ⟨hr,h,NeZero.ne T⟩)))
  have h3 := cop 3 Nat.prime_three (by omega)
  have hpT := cop a.p a.hp hpq.le
  have hqT := cop a.q a.hq le_rfl
  have h3p : Nat.Coprime 3 a.p := (Nat.coprime_primes Nat.prime_three a.hp).2 (by omega)
  have h3q : Nat.Coprime 3 a.q := (Nat.coprime_primes Nat.prime_three a.hq).2 (by omega)
  have hcop := (Nat.coprime_primes a.hp a.hq).2 hpq.ne
  have hL : a.p^6*(3*(a.q^6*T)) = 3*a.p^6*a.q^6*T := by ring
  have hR : a.q^6*(3*(a.p^6*T)) = 3*a.p^6*a.q^6*T := by ring
  have left := arm_lift a.hp (by omega) a.hq (by omega) ho
    (h3p.symm.mul_right ((hcop.pow_right 6).mul_right hpT))
    ((h3q.pow_right 6).mul_right h3) (hqT.pow_left 6) (by rw [hL]; exact hz)
  have right := arm_lift a.hq (by omega) a.hp h5 ho
    (h3q.symm.mul_right ((hcop.symm.pow_right 6).mul_right hqT))
    ((h3p.pow_right 6).mul_right h3) (hpT.pow_left 6) (by rw [hR]; exact hz)
  rw [hL,show a.p^7*(3*(a.q^6*T)) = 3*a.p^7*a.q^6*T by ring] at left
  rw [hR,show a.q^7*(3*(a.p^6*T)) = 3*a.p^6*a.q^7*T by ring] at right
  unfold core gap score
  rw [← sign_sub,mul_sub,← left,← right]
  ring

private theorem arm_bounds {p q : ℕ} (hp : 5 ≤ p) (hq : 5 ≤ q)
    {z x y : ℝ} (hz : z ≤ 12) (hx : 1 ≤ x) (hy : 1 ≤ y) :
    0 ≤ wideArm p q z x y ∧ wideArm p q z x y ≤ 1 := by
  have hp' : (5:ℝ) ≤ p := by exact_mod_cast hp
  have hq' : (5:ℝ) ≤ q := by exact_mod_cast hq
  have tent (a b : ℝ) (ha : 1 ≤ a) (hb : 1 ≤ b) :
      0 ≤ innerTent p z a b ∧ innerTent p z a b ≤ 12 := by
    refine ⟨le_max_left _ _,max_le (by norm_num) (min_le_of_left_le ?_)⟩
    have hp0 : 0 < (p:ℝ) := by linarith
    have h : 1/(p:ℝ) < 1 := (div_lt_one hp0).mpr (by linarith)
    exact (mul_le_mul_of_nonneg_left (by linarith : z-7*a-5/2*b ≤ 12)
      (sub_nonneg.mpr h.le)).trans (by linarith [one_div_pos.mpr hp0])
  obtain ⟨hu,hv,hw⟩ := sparse_weights hq
  have hu' : unitMass q ≤ 1 := (div_le_one (by nlinarith : 0 < (q:ℝ)^2-1)).mpr (by nlinarith)
  have hv' : flatMass q ≤ 1 := (div_le_one (by positivity : 0 < (q:ℝ)+1)).mpr (by linarith)
  have h4 : 1 ≤ (p:ℝ)^4 := one_le_pow₀ (by linarith)
  have hden : 24 ≤ (p:ℝ)^6-(p:ℝ)^4 := by
    rw [show (p:ℝ)^6-(p:ℝ)^4 = (p:ℝ)^4*((p:ℝ)^2-1) by ring]
    exact le_trans (by nlinarith : 24 ≤ (p:ℝ)^2-1)
      (le_mul_of_one_le_left (by nlinarith) h4)
  have hden' : 0 < (p:ℝ)^6-(p:ℝ)^4 := by linarith
  have h := tent x y hx hy
  have h' := tent (flatRatio q*x) (flatRatio q*y)
    (one_le_mul_of_one_le_of_one_le hw hx) (one_le_mul_of_one_le_of_one_le hw hy)
  unfold wideArm
  refine ⟨mul_nonneg (div_nonneg zero_le_one hden'.le)
    (add_nonneg (mul_nonneg hu.le h.1) (mul_nonneg hv.le h'.1)),?_⟩
  rw [one_div,inv_mul_eq_div,div_le_one hden']
  exact le_trans (add_le_add (mul_le_of_le_one_left h.1 hu') (mul_le_of_le_one_left h'.1 hv'))
    (by linarith [h.2,h'.2])

theorem bounded {R : ℕ} [NeZero R] (ho : Odd R) {z t : ℝ} (hz : z ≤ 12) (ht : 1 ≤ t) :
    -1 ≤ block a R z t t ∧ block a R z t t ≤ 1 := by
  have h5 := a.hp5.trans a.hpq.le
  have low (u : Primitive R) : 1 ≤ countDensity u / floorDensity R * t :=
    one_le_mul_of_one_le_of_one_le
      ((one_le_div (floor_bounds R).1).mpr (density_floor R (NeZero.pos R) ho u)) ht
  have bound (u : Primitive R) :
      -1 ≤ core a z (countDensity u / floorDensity R * t)
        (countDensity (primitiveNeg u) / floorDensity R * t) ∧
      core a z (countDensity u / floorDensity R * t)
        (countDensity (primitiveNeg u) / floorDensity R * t) ≤ 1 := by
    have h := arm_bounds a.hp5 h5 hz (low u) (low (primitiveNeg u))
    have h' := arm_bounds h5 a.hp5 hz (low u) (low (primitiveNeg u))
    unfold core
    constructor <;> linarith only [h.1,h.2,h'.1,h'.2]
  have w : 0 ≤ uniformWeight R := by unfold uniformWeight; positivity
  unfold block signAvg pairAvg
  constructor
  · have h : -1 = ∑ _ : Primitive R, uniformWeight R * (-1) := by rw [← sum_mul,stat_sum,one_mul]
    rw [h]
    exact sum_le_sum fun u _ => mul_le_mul_of_nonneg_left (bound u).1 w
  refine le_trans (sum_le_sum fun u _ => ?_) (stat_sum R).le
  exact mul_le_of_le_one_right w (bound u).2

theorem block_cont (R : ℕ) [NeZero R] :
    Continuous (Function.uncurry (fun z t => block a R z t t)) := by
  change Continuous (fun w : ℝ × ℝ => block a R w.1 w.2 w.2)
  unfold block signAvg pairAvg
  apply continuous_finsetSum
  intro u _
  simp only [core,wideArm,innerTent,wideTent]
  fun_prop

/-- A strict signed inequality on the profile persists uniformly at
nearby arguments for arbitrary extensions of small reciprocal-square sum. -/
theorem transfer_cut {R : ℕ} [NeZero R] (ho : Odd R) {z c : ℝ} (hu : z < 12)
    (hc : c = 1 ∨ c = -1) (hn : c * H a R z < 0) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ᶠ y in 𝓝 z, ∀ S : ℕ, ∀ [NeZero S], Odd S →
      (∀ r ∈ S.primeFactors, 5 ≤ r) → beta S < ε →
      c * signAvg S (block a R y) < 0 := by
  let K := fun y x t => c * block a R y x t
  have hcont : Continuous (Function.uncurry (fun y t => K y t t)) :=
    continuous_const.mul (block_cont a R)
  have hfm : ∀ y, y ≤ 12 → noMarks (K y) := by
    intro y hy x t h
    simp only [K, block_unmarked a ho hy x t h, mul_zero]
  have hbd : ∀ y, y ≤ 12 → ∀ t, 1 ≤ t → K y t t ≤ 1 := by
    intro y hy t ht
    rcases hc with rfl|rfl
    · simpa only [K,one_mul] using (bounded a ho hy ht).2
    simpa only [K,neg_one_mul] using (neg_le.mp (bounded a ho hy ht).1)
  obtain ⟨ε,he,ht⟩ := stable_cut (K:=K) (C:=0) hu hcont hfm hbd hn
  refine ⟨ε,he,?_⟩
  filter_upwards [ht] with y hy
  intro S _ hs ps hb
  have hh := hy S hs ps hb
  rw [div_lt_iff₀ (diagMoment_pos ps),zero_mul] at hh
  rw [sign_smul]
  exact hh

end FareyProfile.Vary
#print axioms FareyProfile.Vary.gap_as_distance
#print axioms FareyProfile.Vary.difference
#print axioms FareyProfile.Vary.bounded
#print axioms FareyProfile.Vary.transfer_cut
