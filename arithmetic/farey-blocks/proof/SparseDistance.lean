import CrossCap

/-! Both swapped levels stay strictly inside the total variation range.
The upper bound follows from the common pointwise density floor.
The lower bound uses the exact level-three distance and an absent prime. -/
noncomputable section
namespace FareyProfile
open FareyMoment.Digits Finset

theorem walk3_upper {n : ℕ} (hn : 0 < n) (ho : Odd n) :
    walk3 n ≤ 1 - floorDensity n := by
  by_cases h : n = 1
  · subst n
    simp [walk3_one,floorDensity]
  have h2 : 2 < n := by
    obtain ⟨i,hi⟩ := ho
    omega
  let : NeZero n := ⟨hn.ne'⟩
  have ha : 0 ≤ alpha n := sum_nonneg (fun _ _ => by positivity)
  have hf : floorDensity n ≤ 1 :=
    (floor_bounds n).2.trans (Real.exp_le_one_iff.mpr (neg_nonpos.mpr ha))
  have hle : (∑ _ : Primitive n, uniformWeight n * (2*floorDensity n)) ≤
      pairAvg n (fun x y => min 2 (x+y)) := by
    refine sum_le_sum fun x _ => mul_le_mul_of_nonneg_left ?_ (by unfold uniformWeight; positivity)
    exact le_min (by linarith only [hf]) (by
      rw [two_mul]
      exact add_le_add (density_floor n hn ho x) (density_floor n hn ho (primitiveNeg x)))
  rw [← sum_mul,stat_sum,pairAvg_overlap h2] at hle
  rw [walk3_eq]
  linarith only [hle]

theorem walk3_three : walk3 3 = 1/36 := by
  have h := (pairAvg_overlap (show 2 < 3 by decide)).symm.trans
    (pair_layer_avg Nat.prime_three (show 0 < 1 by decide) (by decide)
      (fun x y => min 2 (x+y)))
  norm_num [layerPair,layerMean,layerWeight,deltaTest,baseWeight,min_def] at h
  rw [walk3_eq]
  linarith only [h]

private theorem tail_odd {T : ℕ} (ht : 0 < T) (htail : ∀ p ∈ T.primeFactors, 11 < p) :
    Odd T := by
  rw [← Nat.not_even_iff_odd,even_iff_two_dvd]
  intro hd
  exact (by decide : ¬ 11 < 2) (htail 2 (Nat.mem_primeFactors.mpr ⟨Nat.prime_two,hd,ht.ne'⟩))

private theorem swap_base_odd {T : ℕ} (ht : 0 < T) (htail : ∀ p ∈ T.primeFactors, 11 < p) :
    Odd (swapBase T) :=
  (by decide : Odd (3*7^6*11^6)).mul (tail_odd ht htail)

private theorem swap_left_mul (T : ℕ) : swapLeft T = 7*swapBase T := by
  unfold swapLeft swapBase
  ring

private theorem swap_right_mul (T : ℕ) : swapRight T = 11*swapBase T := by
  unfold swapRight swapBase
  ring

theorem swap_distances {T : ℕ} (ht : 0 < T) (htail : ∀ p ∈ T.primeFactors, 11 < p)
    (hz : 2/floorDensity (swapBase T) < 12) :
    walk3 (swapLeft T) < 5/6 ∧ walk3 (swapRight T) < 5/6 := by
  have hbase : 0 < swapBase T := by unfold swapBase; positivity
  have hbound (p : ℕ) (hp : p.Prime) (hd : p ∣ swapBase T) : walk3 (p*swapBase T) < 5/6 := by
    have ho := swap_base_odd ht htail
    refine (walk3_upper (Nat.mul_pos hp.pos hbase) ((ho.of_dvd_nat hd).mul ho)).trans_lt ?_
    rw [repeated_floor hp hbase hd]
    rw [div_lt_iff₀ (floor_bounds _).1] at hz
    linarith only [hz]
  rw [swap_left_mul,swap_right_mul]
  exact ⟨hbound 7 (by decide) (dvd_mul_of_dvd_left (by decide : 7 ∣ 3*7^6*11^6) _),
    hbound 11 (by decide) (dvd_mul_of_dvd_left (by decide : 11 ∣ 3*7^6*11^6) _)⟩

theorem swap_lower {T : ℕ} (ht : 0 < T) (htail : ∀ p ∈ T.primeFactors, 11 < p) :
    1/36 < walk3 (swapLeft T) ∧ 1/36 < walk3 (swapRight T) := by
  have hbase : 0 < swapBase T := by unfold swapBase; positivity
  have ho := swap_base_odd ht htail
  have h3 : 3 ∣ swapBase T := dvd_mul_of_dvd_left (by decide : 3 ∣ 3*7^6*11^6) _
  have h7 : 7 ∣ swapBase T := dvd_mul_of_dvd_left (by decide : 7 ∣ 3*7^6*11^6) _
  have h := missing_strict hbase ho h3 (by decide : Nat.Prime 7) (by decide) h7 (by decide)
  rw [walk3_three] at h
  rw [swap_left_mul,swap_right_mul]
  exact ⟨h.trans_le (repeated_cap (by decide : Nat.Prime 7) hbase ho h7).1,
    h.trans_le (repeated_cap (by decide : Nat.Prime 11) hbase ho
      (dvd_mul_of_dvd_left (by decide : 11 ∣ 3*7^6*11^6) _)).1⟩

end FareyProfile
#print axioms FareyProfile.walk3_upper
#print axioms FareyProfile.walk3_three
#print axioms FareyProfile.swap_distances
#print axioms FareyProfile.swap_lower
