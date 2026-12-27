import Assembly

/-! The telescoping bound for odd levels with no prime divisor below five.
This shifts the index in the proof of odd_beta in WeightFloor by one. -/
noncomputable section
namespace FareyProfile
open Finset

theorem rough_beta (n : ℕ) (ho : Odd n) (hq : ∀ q ∈ n.primeFactors, 5 ≤ q) :
    beta n ≤ 1/8 := by
  let f : ℕ → ℝ := fun i => 1/(4*((i:ℝ)+2))
  let g : ℕ → ℕ := fun q => q/2 - 2
  have repr (q) (h : q ∈ n.primeFactors) : q = 2*g q + 5 := by
    obtain ⟨j,hj⟩ := ho.of_dvd_nat (Nat.mem_primeFactors.mp h).2.1
    have h5 := hq q h
    unfold g
    omega
  have inj : Set.InjOn g ↑n.primeFactors := by
    intro q hq' p hp h
    exact (repr q hq').trans ((congrArg (fun i => 2*i+5) h).trans (repr p hp).symm)
  have sub : n.primeFactors.image g ⊆ range n := by
    intro i hi
    obtain ⟨q,h,rfl⟩ := mem_image.mp hi
    have hr := repr q h
    obtain ⟨_,hd,hz⟩ := Nat.mem_primeFactors.mp h
    have hle := Nat.le_of_dvd (Nat.pos_of_ne_zero hz) hd
    rw [mem_range]
    omega
  -- With q = 2*i + 5 the difference f i - f (i+1) is 1/((q-1)*(q+1)).
  have term (i : ℕ) : (1/((2:ℝ)*i+5))^2 ≤ f i - f (i+1) := by
    unfold f
    rw [Nat.cast_add, Nat.cast_one]
    field_simp
    nlinarith
  calc
    beta n ≤ ∑ i ∈ n.primeFactors.image g, (f i - f (i+1)) := by
      rw [beta, sum_image inj]
      apply sum_le_sum
      intro q h
      have hr : (q:ℝ) = 2*(g q:ℝ)+5 := by exact_mod_cast repr q h
      rw [hr]
      exact term _
    _ ≤ ∑ i ∈ range n, (f i - f (i+1)) :=
      sum_le_sum_of_subset_of_nonneg sub (fun i _ _ => (sq_nonneg _).trans (term i))
    _ = f 0 - f n := sum_range_sub' f n
    _ ≤ 1/8 := by
      have h : 0 ≤ f n := by unfold f; positivity
      have h0 : f 0 = 1/8 := by norm_num [f]
      rw [h0]
      exact sub_le_self _ h

end FareyProfile

#print axioms FareyProfile.rough_beta
