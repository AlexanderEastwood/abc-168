import MatchNet

/-!
An exact lower endpoint and a multiplicative net under a separate
reciprocal bound at each prime. At a new factor one can round up to
its flat value times the old floor, or reduce the target to the tail.
No bound on the sum of the squared reciprocals is assumed.
-/
noncomputable section
namespace FareyProfile

def floorDensity (n : ℕ) := ∏ q ∈ n.primeFactors, baseWeight (1/(q:ℝ))

private theorem floor_factors {p e m : ℕ} (hp : p.Prime) (he : 0 < e) (hm : 0 < m) :
    (p^e*m).primeFactors = insert p m.primeFactors := by
  rw [Nat.primeFactors_mul (pow_ne_zero e hp.ne_zero) hm.ne',
    Nat.primeFactors_pow p he.ne', hp.primeFactors, Finset.singleton_union]

theorem floorDensity_mul {p e m : ℕ} (hp : p.Prime) (he : 0 < e) (hm : 0 < m)
    (hc : p.Coprime m) :
    floorDensity (p^e*m) = baseWeight (1/(p:ℝ)) * floorDensity m := by
  have hnot : p ∉ m.primeFactors :=
    fun h => hp.coprime_iff_not_dvd.mp hc (Nat.mem_primeFactors.mp h).2.1
  rw [floorDensity,floor_factors hp he hm,Finset.prod_insert hnot]
  rfl

private def FloorNet (n : ℕ) [NeZero n] (δ : ℝ) :=
  matched n (floorDensity n) ∧ 0 < floorDensity n ∧
    (∀ t : ℝ, floorDensity n ≤ t → t ≤ 1-beta n →
      ∃ z, matched n z ∧ t ≤ z ∧ (1-δ)*z ≤ t)

theorem rough_net (n : ℕ) (hn : 0 < n) (ho : Odd n) {δ : ℝ}
    (hd : 0 ≤ δ) (hd' : δ < 1)
    (hq : ∀ q ∈ n.primeFactors, 5 ≤ q ∧ 1/(q:ℝ) ≤ δ) [NeZero n] :
    matched n (floorDensity n) ∧ 0 < floorDensity n ∧
      (∀ t : ℝ, floorDensity n ≤ t → t ≤ 1-beta n →
        ∃ z, matched n z ∧ t ≤ z ∧ (1-δ)*z ≤ t) := by
  refine odd_induction (P := fun m => ∀ [NeZero m],
    (∀ q ∈ m.primeFactors, 5 ≤ q ∧ 1/(q:ℝ) ≤ δ) → FloorNet m δ) ?_ ?_ n hn ho hq
  · intro _ _
    rw [FloorNet,show floorDensity 1 = 1 by simp [floorDensity],show beta 1 = 0 by simp [beta]]
    refine ⟨matched_one,zero_lt_one,?_⟩
    intro t ht ht'
    exact ⟨1,matched_one,by linarith,by linarith⟩
  intro p e m hp _ he hm _ hc ih _ h
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero m := ⟨hm.ne'⟩
  rw [floor_factors hp he hm] at h
  obtain ⟨h5,hrδ⟩ := h p (Finset.mem_insert_self _ _)
  obtain ⟨hmat,hpos,hcover⟩ := ih (fun q hq' => h q (Finset.mem_insert_of_mem hq'))
  let r : ℝ := 1/(p:ℝ)
  let b := 1-r^2
  have hr : 0 < r := by unfold r; positivity
  have hr' : r ≤ δ := hrδ
  have hr₁ : r < 1 := hr'.trans_lt hd'
  have hb : 0 < b := by unfold b; nlinarith
  have hβ : beta (p^e*m) = r^2 + beta m := prime_sum hp he hm hc _
  rw [FloorNet,floorDensity_mul hp he hm ((Nat.coprime_pow_left_iff he p m).mp hc),hβ]
  refine ⟨matched_mul hc (matched_base hp he h5) hmat,
    mul_pos (mul_pos hb (sub_pos.mpr hr₁)) hpos,?_⟩
  intro t ht ht'
  have hflat : matched (p^e) b := matched_flat hp he
  by_cases ht₁ : t ≤ b * floorDensity m
  · refine ⟨b * floorDensity m,matched_mul hc hflat hmat,ht₁,?_⟩
    rw [← mul_assoc,mul_comm (1-δ)]
    exact le_trans (mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left (sub_le_sub_left hr' 1) hb.le) hpos.le) ht
  have hlow : floorDensity m ≤ t/b := by
    rw [le_div_iff₀ hb,mul_comm]
    exact (lt_of_not_ge ht₁).le
  have hhigh : t/b ≤ 1-beta m := by
    rw [div_le_iff₀ hb]
    have hbm : 0 ≤ beta m := Finset.sum_nonneg fun _ _ => sq_nonneg _
    unfold b
    nlinarith [mul_nonneg (sq_nonneg r) hbm]
  obtain ⟨z,hz,hz₁,hz₂⟩ := hcover (t/b) hlow hhigh
  refine ⟨b*z,matched_mul hc hflat hz,?_,?_⟩
  · rw [mul_comm]
    exact (div_le_iff₀ hb).mp hz₁
  · rw [mul_comm b,← mul_assoc]
    exact (le_div_iff₀ hb).mp hz₂

end FareyProfile
#print axioms FareyProfile.floorDensity_mul
#print axioms FareyProfile.rough_net
