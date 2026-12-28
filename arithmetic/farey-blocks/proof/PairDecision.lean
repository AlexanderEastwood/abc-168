import PairBarrier

/-!
Complete two-prime classification for the 7 and 11 exponent exchange
in the open score window. No hypothesis on the shape of the folded
profile or on any external computational certificate is required.
-/
noncomputable section
namespace FareyProfile

private theorem single_floor {p : ℕ} (hp : p.Prime) (hl : 11 < p) :
    9/10 ≤ floorDensity p := by
  rw [floorDensity,hp.primeFactors,Finset.prod_singleton]
  have hh : (12:ℝ) ≤ p := by exact_mod_cast (show 12 ≤ p by omega)
  have hu := one_div_le_one_div_of_le (by norm_num) hh
  have h₂ : 0 ≤ 1/(p:ℝ) := by positivity
  have hl' : 1/144 ≥ (1/(p:ℝ))^2 := by nlinarith
  unfold baseWeight
  exact le_trans (by norm_num : (9:ℝ)/10 ≤ (143/144)*(11/12))
    (mul_le_mul (by linarith) (by linarith) (by norm_num) (by linarith))

private theorem size_domains {p q : ℕ} (hp : p.Prime) (hq : q.Prime) (ho : p < q)
    (hl : 19 ≤ p) (hr : p = 19 → 37 ≤ q) :
    (19 ≤ p ∧ 37 ≤ q) ∨ (23 ≤ p ∧ 29 ≤ q) := by
  by_cases he : p = 19
  · exact Or.inl ⟨hl,hr he⟩
  have hm : 23 ≤ p := by
    by_contra! h
    interval_cases p <;> contradiction
  have hq' : 24 ≤ q := by omega
  refine Or.inr ⟨hm,?_⟩
  by_contra! h
  interval_cases q <;> norm_num at hq

theorem pair_reversal {p q : ℕ} (hp : p.Prime) (hq : q.Prime)
    (ho : p < q) (hl : 19 ≤ p) (hr : p = 19 → 37 ≤ q) (B : ℕ) :
    blockReversal (p*q) B := by
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero q := ⟨hq.ne_zero⟩
  have hc := (Nat.coprime_primes hp hq).mpr ho.ne
  have hs := (Nat.squarefree_mul hc).mpr ⟨hp.squarefree,hq.squarefree⟩
  have hor := (hp.odd_of_ne_two (by omega)).mul (hq.odd_of_ne_two (by omega))
  have hr' : 1 < p*q := by nlinarith
  have hpr (r : ℕ) (h : r ∈ (p*q).primeFactors) : 11 < r := by
    rw [Nat.primeFactors_mul hp.ne_zero hq.ne_zero,hp.primeFactors,hq.primeFactors] at h
    simp only [Finset.mem_union,Finset.mem_singleton] at h
    omega
  refine reverse_endpoint hr' hor hs hpr B ?_ ?_
  · rw [block_floor hc]
    exact lt_of_lt_of_le (by norm_num : (19:ℝ)/24 < (9/10)*(9/10))
      (mul_le_mul (single_floor hp (by omega)) (single_floor hq (by omega))
        (by norm_num) (floor_bounds p).1.le)
  rw [pair_core_eq hp hq (by omega) ho le_rfl]
  exact pair_negative (size_domains hp hq ho hl hr)

theorem pair_strict_block {p q S B : ℕ} (hp : p.Prime) (hq : q.Prime)
    (hl : 11 < p) (ho : p < q) (h : ¬(19 ≤ p ∧ (p = 19 → 37 ≤ q)))
    (hs : admissibleTail (p*q) S B) : 0 < swapGap (p*q*S) := by
  by_cases hsmall : p < 19
  · exact blocker hp hl hsmall hs.2.2.2.2.2 (dvd_mul_of_dvd_left (dvd_mul_right p q) S)
  have he : p = 19 := by omega
  have hq₁ : 20 ≤ q := by omega
  have hq₂ : q < 37 := by omega
  have hm : q = 23 ∨ q = 29 ∨ q = 31 := by
    interval_cases q <;> first | omega | norm_num at hq
  subst p
  exact blocked_partner hm hs

theorem pair_reversal_iff {p q : ℕ} (hp : p.Prime) (hq : q.Prime)
    (hl : 11 < p) (ho : p < q) (B : ℕ) :
    blockReversal (p*q) B ↔ 19 ≤ p ∧ (p = 19 → 37 ≤ q) := by
  constructor
  · rintro ⟨S,hs,_,_,hn⟩
    by_contra h
    exact (pair_strict_block hp hq hl ho h hs).not_ge hn.le
  exact fun h => pair_reversal hp hq ho h.1 h.2 B

end FareyProfile
#print axioms FareyProfile.pair_reversal
#print axioms FareyProfile.pair_strict_block
#print axioms FareyProfile.pair_reversal_iff
