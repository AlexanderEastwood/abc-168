import PairUpper
import PrimeBoundary

noncomputable section
namespace FareyProfile

/-- A positive profile throughout the active interval gives strict
positivity on every admissible extension, even if the unit scale is
the only strictly positive term. -/
theorem positive_forced {R S B : ℕ} [NeZero R] (ho : Odd R) (h : admissibleTail R S B)
    (hpos : ∀ z : ℝ, 19/2 < z → z < 12 → 0 < blockKernel R z 1 1) :
    0 < swapGap (R*S) := by
  obtain ⟨hs,hos,_,ps,hc,ht⟩ := h
  let : NeZero S := ⟨hs.ne'⟩
  let z := swapScore (R*S)
  have low : 19/2 < z := ht.2.2.2.2.1
  have high : z < 12 := ht.2.2.2.2.2.1
  have h5 : ∀ p ∈ S.primeFactors, 5 ≤ p := fun p hp => by have := ps p hp; omega
  rw [swapGap,swap_difference ht.2.1 ht.2.2.2.1 high.le,block_crt hc]
  refine mul_pos (gap_factor _).1
    (sign_strict hos h5 _ (block_no_marks ho high.le) ?_ (hpos z low high))
  intro t h₁
  change 0 ≤ blockKernel R z t t
  rw [block_scale R z h₁]
  apply mul_nonneg (zero_le_one.trans h₁)
  rcases le_or_gt (z/t) (19/2) with hb|hb
  · exact (block_zero ho hb).ge
  exact (hpos _ hb ((div_le_self (by linarith : 0 ≤ z) h₁).trans_lt high)).le

theorem blocked_partner {q S B : ℕ} (hq : q = 23 ∨ q = 29 ∨ q = 31)
    (h : admissibleTail (19*q) S B) : 0 < swapGap (19*q*S) := by
  have hp : q.Prime := by rcases hq with rfl|rfl|rfl <;> decide
  have h19 : Nat.Prime 19 := by decide
  have ho : 19 < q := by omega
  let : NeZero q := ⟨hp.ne_zero⟩
  have hor : Odd (19*q) := (by decide : Odd 19).mul (hp.odd_of_ne_two (by omega))
  apply positive_forced hor h
  intro z hl hu
  rcases lt_or_ge z swapRoot with hlow|hhi
  · simp only [blockKernel,mul_one]
    have pr (p : ℕ) (hmem : p ∈ (19*q).primeFactors) : 5 ≤ p := by
      rw [Nat.primeFactors_mul (by decide) hp.ne_zero,h19.primeFactors,hp.primeFactors] at hmem
      simp only [Finset.mem_union,Finset.mem_singleton] at hmem
      omega
    apply sign_strict hor pr _ (kernel_zero hu.le)
    · intro t ht
      rw [kernel_diag,sub_nonneg]
      exact swap_arm_nonneg ht (hlow.le.trans (le_mul_of_one_le_right (by norm_num [swapRoot]) ht))
    rw [kernel_diag,sub_pos]
    exact swap_arm_before le_rfl (by simpa using hl) (by simpa using hlow)
  rw [pair_core_eq h19 hp (by decide) ho hu.le]
  exact forbidden_pair hq hhi hu.le

end FareyProfile
#print axioms FareyProfile.positive_forced
#print axioms FareyProfile.blocked_partner
