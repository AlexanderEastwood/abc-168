import PairWindow

noncomputable section
namespace FareyProfile

def pairCore (p q : ℕ) (z : ℝ) :=
  unitMass q * (unitMass p * coreGap z 1 + flatMass p * coreGap z (flatRatio p)) +
  flatMass q * (unitMass p * coreGap z (flatRatio q) +
    flatMass p * coreGap z (flatRatio p * flatRatio q))

theorem pair_core_eq {p q : ℕ} [NeZero p] [NeZero q] (hp : p.Prime) (hq : q.Prime)
    (hl : 11 < p) (ho : p < q) {z : ℝ} (hz : z ≤ 12) :
    blockKernel (p*q) z 1 1 = pairCore p q z := by
  have hc := (Nat.coprime_primes hp hq).mpr ho.ne
  have hp5 : 5 ≤ p := by omega
  have hq5 : 5 ≤ q := by omega
  have h1 := sign_sparse (e:=1) hp hp5 (by decide) (hq.odd_of_ne_two (by omega))
    (by simpa using hc : (p^1).Coprime q) _ (kernel_zero hz)
  have h2 := sign_sparse (e:=1) (n:=1) hq hq5 (by decide) (by decide)
    (Nat.coprime_one_right _) _ (fold_no_marks hp5 (kernel_zero hz))
  rw [sign_one] at h2
  simp only [pow_one,mul_one] at h1 h2
  simp only [blockKernel,mul_one]
  rw [h1]
  change signAvg q (foldPrime p (swapKernel z)) = _
  rw [h2]
  simp only [foldPrime,mul_one,kernel_diag,pairCore,coreGap]

private theorem core_lower {z t : ℝ} (ht : 1 ≤ t) (hl : 32/3*t ≤ z) (hu : z ≤ 12*t) :
    -(371/30*t-z)/154608960 ≤ coreGap z t ∧
    (176/15*t-z)/9680832 - (371/30*t-z)/154608960 ≤ coreGap z t := by
  rw [high_tents ht hl]
  have hm := max_le (show 0 ≤ (371/30*t-z)/154608960 by linarith)
    (min_le_right (10*(z-133/12*t)/154608960) ((371/30*t-z)/154608960))
  constructor
  · linarith only [hm, le_max_left (0:ℝ) ((176/15*t-z)/9680832)]
  exact sub_le_sub (le_max_right _ _) hm

private theorem core_double_lower {z t : ℝ} (ht : 1 ≤ t) (hl : 32/3*t ≤ z)
    (hu : z ≤ 133/12*t) : (176/15*t-z)/9680832 ≤ coreGap z t := by
  rw [high_tents ht hl]
  rw [max_eq_left (min_le_of_left_le (show 10*(z-133/12*t)/154608960 ≤ 0 by linarith)),
    sub_zero]
  exact le_max_right _ _

theorem forbidden_pair {q : ℕ} (hq : q = 23 ∨ q = 29 ∨ q = 31) {z : ℝ}
    (hl : swapRoot ≤ z) (hu : z ≤ 12) : 0 < pairCore 19 q z := by
  unfold swapRoot at hl
  have h1 := (core_lower (t:=1) (z:=z) le_rfl (by linarith) (by linarith)).1
  have h2 := (core_lower (t:=19/18) (z:=z) (by norm_num) (by linarith) (by linarith)).2
  rcases hq with rfl|rfl|rfl
  · have h3 := (core_lower (t:=23/22) (z:=z) (by norm_num) (by linarith) (by linarith)).2
    have h4 : 0 ≤ coreGap z (19/18*(23/22)) :=
      sub_nonneg.mpr (swap_arm_nonneg (by norm_num) (by unfold swapRoot; linarith))
    norm_num [pairCore,unitMass,flatMass,flatRatio] at h1 h2 h3 h4 ⊢
    linarith only [h1,h2,h3,h4,hu]
  · have h3 := (core_lower (t:=29/28) (z:=z) (by norm_num) (by linarith) (by linarith)).2
    have h4 := core_double_lower (t:=19/18*(29/28)) (z:=z) (by norm_num) (by linarith) (by linarith)
    norm_num [pairCore,unitMass,flatMass,flatRatio] at h1 h2 h3 h4 ⊢
    linarith only [h1,h2,h3,h4,hu]
  · have h3 := (core_lower (t:=31/30) (z:=z) (by norm_num) (by linarith) (by linarith)).2
    have h4 := core_double_lower (t:=19/18*(31/30)) (z:=z) (by norm_num) (by linarith) (by linarith)
    norm_num [pairCore,unitMass,flatMass,flatRatio] at h1 h2 h3 h4 ⊢
    linarith only [h1,h2,h3,h4,hu]

end FareyProfile
#print axioms FareyProfile.pair_core_eq
#print axioms FareyProfile.forbidden_pair
