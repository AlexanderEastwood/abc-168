import SparseOrder

noncomputable section
namespace FareyProfile
open Finset

def diagMoment (n : ℕ) := ∏ p ∈ n.primeFactors, (unitMass p + flatMass p * flatRatio p)

theorem diagMoment_pos {n : ℕ} (ht : ∀ p ∈ n.primeFactors, 5 ≤ p) :
    0 < diagMoment n := by
  refine prod_pos fun p hp => ?_
  obtain ⟨hu,hv,hw⟩ := sparse_weights (ht p hp)
  exact add_pos hu (mul_pos hv (zero_lt_one.trans_le hw))

theorem diagMoment_mul {p e m : ℕ} (hp : p.Prime) (he : 0 < e) (hm : 0 < m)
    (hc : Nat.Coprime (p^e) m) :
    diagMoment (p^e*m) = (unitMass p + flatMass p * flatRatio p) * diagMoment m :=
  prime_prod hp he hm hc _

theorem flat_floor {p : ℕ} (h : 5 ≤ p) :
    flatRatio p * baseWeight (1/(p:ℝ)) = 1-(1/(p:ℝ))^2 := by
  have hp : (5:ℝ) ≤ p := by exact_mod_cast h
  have hp' : 0 < (p:ℝ) := by linarith
  have hq : 0 < (p:ℝ)-1 := by linarith
  unfold flatRatio baseWeight
  field_simp

theorem sign_cut {n : ℕ} [NeZero n] (ho : Odd n)
    (ht : ∀ p ∈ n.primeFactors, 5 ≤ p) (H : ℝ → ℝ → ℝ) (hf : noMarks H)
    {A B C : ℝ} (hB : 0 < B) (hne : A < B*(1-2*beta n))
    (hd : ∀ t : ℝ, 1 ≤ t → H t t - C*t ≤ A*t-B) :
    signAvg n H < C * diagMoment n := by
  refine @odd_induction (fun m => ∀ [NeZero m], (∀ p ∈ m.primeFactors, 5 ≤ p) →
    ∀ G : ℝ → ℝ → ℝ, noMarks G → ∀ A B C : ℝ, 0 < B → A < B*(1-2*beta m) →
    (∀ t : ℝ, 1 ≤ t → G t t - C*t ≤ A*t-B) → signAvg m G < C * diagMoment m) ?_ ?_
    n (NeZero.pos n) ho _ ht H hf A B C hB hne hd
  · intro _ _ G _ X Y Z _ hxy hg
    rw [sign_one]
    simp [beta] at hxy
    rw [show diagMoment 1 = 1 by simp [diagMoment]]
    linarith only [hxy,hg 1 le_rfl]
  intro p e m hp _ he hm hom hc ih _ hpr G hg X Y Z hy hxy hdg
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero m := ⟨hm.ne'⟩
  rw [Nat.primeFactors_mul (pow_ne_zero e hp.ne_zero) hm.ne',
    Nat.primeFactors_pow p he.ne',hp.primeFactors,Finset.singleton_union] at hpr
  have h5 := hpr p (Finset.mem_insert_self _ _)
  obtain ⟨hu,hv,hw⟩ := sparse_weights h5
  have hβ : 0 ≤ beta m := Finset.sum_nonneg (fun _ _ => sq_nonneg _)
  rw [show beta (p^e*m) = (1/(p:ℝ))^2 + beta m from prime_sum hp he hm hc _] at hxy
  rw [sign_sparse hp h5 he hom hc G hg,diagMoment_mul hp he hm hc,← mul_assoc]
  refine ih (fun q hq => hpr q (Finset.mem_insert_of_mem hq)) (foldPrime p G) (fold_no_marks h5 hg) _ _ _
    (mul_pos (add_pos hu hv) hy) (sparse_decrease h5 hβ hy hxy) ?_
  intro t ht'
  have h₁ := mul_le_mul_of_nonneg_left (hdg t ht') hu.le
  have h₂ := mul_le_mul_of_nonneg_left
    (hdg (flatRatio p*t) (one_le_mul_of_one_le_of_one_le hw ht')) hv.le
  unfold foldPrime
  linarith only [h₁,h₂]

end FareyProfile
#print axioms FareyProfile.diagMoment_pos
#print axioms FareyProfile.diagMoment_mul
#print axioms FareyProfile.sign_cut
#print axioms FareyProfile.flat_floor
