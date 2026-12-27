import Plateau
import PoissonLimitExistence
import PoissonLimitTail

/-!
Choose a squarefree odd tail above any prescribed prime cutoff.
A small sum of squared reciprocals keeps every factor close to one.
The first partial product below U then still exceeds L.
-/
noncomputable section
namespace FareyProfile
open Finset Real

private theorem cross_prod {L U : ℝ} (hU : U < 1) (s : Finset ℕ) (f : ℕ → ℝ)
    (hf : ∀ p ∈ s, 0 < f p ∧ L < f p*U) (hu : ∏ p ∈ s, f p < U) :
    ∃ t ⊆ s, L < ∏ p ∈ t, f p ∧ ∏ p ∈ t, f p < U := by
  induction s using Finset.induction_on with
  | empty =>
    rw [prod_empty] at hu
    exact (hu.not_ge hU.le).elim
  | @insert p s hp ih =>
    by_cases h : ∏ q ∈ s, f q < U
    · obtain ⟨t,ht,hlo,hhi⟩ := ih (fun q hq => hf q (mem_insert_of_mem hq)) h
      exact ⟨t,ht.trans (subset_insert _ _),hlo,hhi⟩
    refine ⟨insert p s,Subset.rfl,?_,hu⟩
    rw [prod_insert hp]
    obtain ⟨hpos,hlt⟩ := hf p (mem_insert_self _ _)
    exact hlt.trans_le (mul_le_mul_of_nonneg_left (le_of_not_gt h) hpos.le)

private theorem cross_squarefree (s : Finset ℕ) (hs : ∀ p ∈ s, p.Prime) :
    Squarefree (∏ p ∈ s, p) := by
  induction s using Finset.induction_on with
  | empty => simp
  | @insert p s hp ih =>
    have hprime := hs p (mem_insert_self _ _)
    have ht (q) (hq : q ∈ s) := hs q (mem_insert_of_mem hq)
    have hc : p.Coprime (∏ q ∈ s, q) := by
      apply Nat.coprime_prod_right_iff.mpr
      intro q hq
      exact (Nat.coprime_primes hprime (ht q hq)).mpr fun h => hp (h.symm ▸ hq)
    rw [prod_insert hp,Nat.squarefree_mul hc]
    exact ⟨hprime.squarefree,ih ht⟩

theorem first_crossing_squarefree {L U ε : ℝ} (hL : 0 < L) (hLU : L < U) (hU : U < 1)
    (hε : 0 < ε) (B : ℕ) :
    ∃ T : ℕ, 0 < T ∧ Odd T ∧ Squarefree T ∧ (∀ p ∈ T.primeFactors, B < p) ∧
      L < floorDensity T ∧ floorDensity T < U ∧ beta T < ε := by
  let δ := min ((U-L)/2) (1/((B:ℝ)+1))
  have hd : 0 < δ := lt_min (by linarith) (by positivity)
  have hU0 := hL.trans hLU
  obtain ⟨n,_,ho,ha,hb⟩ := transition_modulus (-log U) (min ε (δ^2))
    (neg_nonneg.mpr (log_nonpos hU0.le hU.le)) (by positivity)
  have hf : floorDensity n < U := by
    refine (floor_bounds _).2.trans_lt ?_
    exact (exp_lt_exp.mpr (show -alpha n < log U by linarith)).trans_eq (exp_log hU0)
  have hsmall (p : ℕ) (h : p ∈ n.primeFactors) : 1/(p:ℝ) < δ := by
    have hsq := (beta_term h).trans_lt (hb.trans_le (min_le_right _ _))
    nlinarith
  have hlarge (p : ℕ) (h : p ∈ n.primeFactors) : B < p := by
    have hr : 1/(p:ℝ) < 1/((B:ℝ)+1) := (hsmall p h).trans_le (min_le_right _ _)
    have hp : (0:ℝ) < p := by exact_mod_cast (Nat.prime_of_mem_primeFactors h).pos
    by_contra! hle
    have h' : (p:ℝ) ≤ B := by exact_mod_cast hle
    exact hr.not_ge (one_div_le_one_div_of_le hp (by linarith))
  have hfactor (p : ℕ) (h : p ∈ n.primeFactors) :
      0 < baseWeight (1/(p:ℝ)) ∧ L < baseWeight (1/(p:ℝ))*U := by
    let r := 1/(p:ℝ)
    have hr : 0 ≤ r := by unfold r; positivity
    have hr' : r < (U-L)/2 := (hsmall p h).trans_le (min_le_left _ _)
    have hlow : 1-2*r ≤ baseWeight r := by
      unfold baseWeight
      nlinarith [show 0 ≤ r^3 by positivity]
    refine ⟨by linarith,?_⟩
    refine lt_of_lt_of_le ?_ (mul_le_mul_of_nonneg_right hlow hU0.le)
    nlinarith [mul_nonneg hr (sub_nonneg.mpr hU.le)]
  obtain ⟨s,hs,hlo,hhi⟩ := cross_prod hU n.primeFactors
    (fun p => baseWeight (1/(p:ℝ))) hfactor hf
  have hp (p : ℕ) (h : p ∈ s) := Nat.prime_of_mem_primeFactors (hs h)
  let T := ∏ p ∈ s, p
  have hpos : 0 < T := prod_pos fun p h => (hp p h).pos
  have hT : T.primeFactors = s := Nat.primeFactors_prod hp
  have hodd : Odd T := by
    apply ho.of_dvd_nat
    exact dvd_trans (prod_dvd_prod_of_subset s n.primeFactors (fun p => p) hs)
      (Nat.prod_primeFactors_dvd n)
  refine ⟨T,hpos,hodd,cross_squarefree s hp,?_⟩
  rw [floorDensity,beta,hT]
  exact ⟨fun p h => hlarge p (hs h),hlo,hhi,
    lt_of_le_of_lt (sum_le_sum_of_subset_of_nonneg hs (fun _ _ _ => sq_nonneg _))
      (hb.trans_le (min_le_left _ _))⟩

theorem first_crossing {L U ε : ℝ} (hL : 0 < L) (hLU : L < U) (hU : U < 1)
    (hε : 0 < ε) (B : ℕ) :
    ∃ T : ℕ, 0 < T ∧ Odd T ∧ (∀ p ∈ T.primeFactors, B < p) ∧
      L < floorDensity T ∧ floorDensity T < U ∧ beta T < ε := by
  obtain ⟨T,ht,ho,_,h⟩ := first_crossing_squarefree hL hLU hU hε B
  exact ⟨T,ht,ho,h⟩

end FareyProfile
#print axioms FareyProfile.first_crossing_squarefree
#print axioms FareyProfile.first_crossing
