import Assembly

/-! Existence of moduli simultaneously realizing a large sum of prime
reciprocals and small sum of squared prime reciprocals. -/
noncomputable section
namespace FareyProfile
open Finset Filter Topology

private theorem large_tail (t : Finset ℕ) (A : ℝ) :
    ∃ s : Finset ℕ, Disjoint s t ∧ (∀ p ∈ s, Nat.Prime p) ∧
      A < ∑ p ∈ s, 1 / (p:ℝ) := by
  let f : ℕ → ℝ := Set.indicator {p | Nat.Prime p} (fun n : ℕ => (1:ℝ)/n)
  have hn : 0 ≤ f := Set.indicator_nonneg (fun _ _ => by positivity)
  have h : ∃ u : Finset ℕ, A + ∑ p ∈ t, f p < ∑ p ∈ u, f p := by
    by_contra! bad
    exact not_summable_one_div_on_primes (summable_of_sum_le hn bad)
  obtain ⟨u,hu⟩ := h
  let s := (u ∪ t) \ t
  have hv : A < ∑ p ∈ s, f p := by
    have inc : ∑ p ∈ u, f p ≤ ∑ p ∈ u ∪ t, f p :=
      sum_le_sum_of_subset_of_nonneg subset_union_left (fun p _ _ => hn p)
    rw [← sum_sdiff (subset_union_right : t ⊆ u ∪ t)] at inc
    exact (add_lt_add_iff_right _).mp (hu.trans_le inc)
  refine ⟨s.filter Nat.Prime,disjoint_left.mpr ?_,fun _ hp => (mem_filter.mp hp).2,?_⟩
  · intro p hp
    exact (mem_sdiff.mp (mem_filter.mp hp).1).2
  · rw [sum_filter]
    convert hv using 1
    apply sum_congr rfl
    intro i _
    by_cases hi : Nat.Prime i <;> simp [f,hi]

theorem transition_modulus (A ε : ℝ) (hA : 0 ≤ A) (he : 0 < ε) :
    ∃ n : ℕ, 2 < n ∧ Odd n ∧ A < alpha n ∧ beta n < ε := by
  have hs : Summable (fun m : ℕ => (1/(m:ℝ))^2) := by
    simpa only [one_div, inv_pow] using (Real.summable_one_div_nat_pow.mpr (by decide : 1 < 2))
  obtain ⟨t,ht⟩ := summable_iff_vanishing_norm.mp hs ε he
  obtain ⟨s,hd,hp,ha⟩ := large_tail (insert 2 t) A
  let n := ∏ p ∈ s, p
  have hn : n.primeFactors = s := Nat.primeFactors_prod hp
  have hn' : 0 < n := prod_pos fun p h => (hp p h).pos
  have h2 : 2 ∉ s := fun h => disjoint_left.mp hd h (mem_insert_self _ _)
  have ho : Odd n := by
    rw [← Nat.not_even_iff_odd,even_iff_two_dvd]
    intro h
    exact h2 (hn ▸ Nat.mem_primeFactors.mpr ⟨Nat.prime_two,h,hn'.ne'⟩)
  have hs' : s.Nonempty := by
    by_contra hempty
    rw [not_nonempty_iff_eq_empty.mp hempty,sum_empty] at ha
    exact ha.not_ge hA
  obtain ⟨p,hmem⟩ := hs'
  have hne : 2 ≠ p := by rintro rfl; exact h2 hmem
  have hl := lt_of_le_of_ne (hp p hmem).two_le hne
  have hle := Nat.le_of_dvd hn' (Nat.mem_primeFactors.mp (show p ∈ n.primeFactors by rwa [hn])).2.1
  refine ⟨n,hl.trans_le hle,ho,by rwa [alpha, hn],?_⟩
  rw [beta,hn]
  have hdt : Disjoint s t := hd.mono_right (subset_insert _ _)
  exact (le_abs_self _).trans_lt (by simpa only [Real.norm_eq_abs] using ht s hdt)

theorem transition_sequence :
    ∃ n : ℕ → ℕ, (∀ k, 2 < n k ∧ Odd (n k)) ∧
    Tendsto (fun k => alpha (n k)) atTop atTop ∧
    Tendsto (fun k => beta (n k)) atTop (𝓝 0) := by
  choose n hn ho ha hb using
    fun k : ℕ => transition_modulus (k:ℝ) (1/((k:ℝ)+1)) (by positivity) (by positivity)
  exact ⟨n,fun k => ⟨hn k,ho k⟩,
    tendsto_atTop_mono (fun k => (ha k).le) tendsto_natCast_atTop_atTop,
    squeeze_zero (fun k => sum_nonneg fun p _ => sq_nonneg _)
      (fun k => (hb k).le) tendsto_one_div_add_atTop_nhds_zero_nat⟩

end FareyProfile
#print axioms FareyProfile.transition_modulus
#print axioms FareyProfile.transition_sequence
