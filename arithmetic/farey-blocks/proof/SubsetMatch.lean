import RoughNet
import OddBeta

/-!
For every subset of the distinct prime divisors, use the lower local
density at exactly those divisors and the flat density at the others.
Both orientations realize the same product.
-/
noncomputable section
namespace FareyProfile
open Finset

def flatDensity (N : ℕ) := ∏ q ∈ N.primeFactors, (1-(1/(q:ℝ))^2)
def lowProd (S : Finset ℕ) := ∏ q ∈ S, (1-1/(q:ℝ))

theorem floor_eq_flat_low (N : ℕ) :
    floorDensity N = flatDensity N * lowProd N.primeFactors := by
  simp only [floorDensity,baseWeight,prod_mul_distrib,flatDensity,lowProd]

theorem matched_subset (N : ℕ) (hn : 0 < N) (ho : Odd N)
    (hq : ∀ q ∈ N.primeFactors, 5 ≤ q) [NeZero N] (S : Finset ℕ)
    (hs : S ⊆ N.primeFactors) : matched N (flatDensity N * lowProd S) := by
  refine odd_induction (P := fun m => ∀ [NeZero m], (∀ q ∈ m.primeFactors, 5 ≤ q) →
    ∀ T : Finset ℕ, T ⊆ m.primeFactors → matched m (flatDensity m * lowProd T))
    ?_ ?_ N hn ho hq S hs
  · intro _ _ T hT
    have ht : T = ∅ := by simpa using hT
    simpa [ht,flatDensity,lowProd] using matched_one
  intro p e m hp _ he hm _ hc ih _ h T hT
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero m := ⟨hm.ne'⟩
  have hfac : (p^e*m).primeFactors = insert p m.primeFactors := by
    rw [Nat.primeFactors_mul (pow_ne_zero e hp.ne_zero) hm.ne',
      Nat.primeFactors_pow p he.ne',hp.primeFactors,singleton_union]
  have hnot : p ∉ m.primeFactors := by
    intro hpm
    exact hp.coprime_iff_not_dvd.mp ((Nat.coprime_pow_left_iff he p m).mp hc)
      (Nat.mem_primeFactors.mp hpm).2.1
  rw [hfac] at h hT
  have hm5 : ∀ q ∈ m.primeFactors, 5 ≤ q := fun q hq' => h q (mem_insert_of_mem hq')
  have hsub : T.erase p ⊆ m.primeFactors := by
    intro q hi
    obtain ⟨hqp,hqt⟩ := mem_erase.mp hi
    exact (mem_insert.mp (hT hqt)).resolve_left hqp
  have htail := ih hm5 _ hsub
  rw [flatDensity,hfac,prod_insert hnot]
  by_cases hpT : p ∈ T
  · have heq : lowProd T = (1-1/(p:ℝ)) * lowProd (T.erase p) :=
      (mul_prod_erase T (fun q => 1-1/(q:ℝ)) hpT).symm
    rw [heq,mul_mul_mul_comm]
    exact matched_mul hc (matched_base hp he (h p (mem_insert_self _ _))) htail
  · rw [erase_eq_of_notMem hpT] at htail
    rw [mul_assoc]
    exact matched_mul hc (matched_flat hp he) htail

private theorem flat_bound (S : Finset ℕ) (f : ℕ → ℝ)
    (h : ∀ q ∈ S, 0 ≤ f q ∧ f q ≤ 1) :
    1 - ∑ q ∈ S, f q ≤ ∏ q ∈ S, (1-f q) := by
  induction S using Finset.induction_on with
  | empty => simp
  | @insert q T hq ih =>
    have ht : ∀ p ∈ T, 0 ≤ f p ∧ f p ≤ 1 := fun p hp => h p (mem_insert_of_mem hp)
    obtain ⟨h0,h1⟩ := h q (mem_insert_self _ _)
    rw [sum_insert hq,prod_insert hq]
    refine le_trans ?_ (mul_le_mul_of_nonneg_left (ih ht) (sub_nonneg.mpr h1))
    have hs : 0 ≤ ∑ p ∈ T, f p := sum_nonneg fun p hp => (ht p hp).1
    nlinarith [mul_nonneg h0 hs]

theorem flat_lower (N : ℕ) (ho : Odd N) (hq : ∀ q ∈ N.primeFactors, 5 ≤ q) :
    7/8 ≤ flatDensity N := by
  have hb := rough_beta N ho hq
  have hf (q : ℕ) (h : q ∈ N.primeFactors) : (1/(q:ℝ))^2 ≤ beta N :=
    single_le_sum (f := fun p : ℕ => (1/(p:ℝ))^2) (fun _ _ => sq_nonneg _) h
  refine le_trans (show 7/8 ≤ 1-beta N by linarith) ?_
  exact flat_bound N.primeFactors (fun p : ℕ => (1/(p:ℝ))^2)
    (fun q h => ⟨sq_nonneg _, (hf q h).trans (by linarith)⟩)

end FareyProfile
#print axioms FareyProfile.matched_subset
#print axioms FareyProfile.flat_lower
#print axioms FareyProfile.floor_eq_flat_low
