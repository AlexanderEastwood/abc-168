import SparseBound
import SignAverage

/-! For tests vanishing on every marked pair the surviving factors act
by two diagonal scalings. A linear upper bound on the diagonal therefore
propagates over all prime factors, without enumerating their subsets. -/
noncomputable section
namespace FareyProfile

def noMarks (H : ℝ → ℝ → ℝ) :=
  ∀ x y : ℝ, (2 ≤ x ∧ 1 ≤ y ∨ 2 ≤ y ∧ 1 ≤ x) → H x y = 0

private theorem noMarks_scale {H : ℝ → ℝ → ℝ} (hf : noMarks H)
    {x y : ℝ} (hx : 1 ≤ x) (hy : 1 ≤ y) :
    noMarks (fun a b => H (a*x) (b*y)) := by
  intro a b hab
  apply hf
  rcases hab with ⟨ha,hb⟩ | ⟨hb,ha⟩
  · exact Or.inl ⟨ha.trans (le_mul_of_one_le_right (by linarith) hx),one_le_mul_of_one_le_of_one_le hb hy⟩
  · exact Or.inr ⟨hb.trans (le_mul_of_one_le_right (by linarith) hy),one_le_mul_of_one_le_of_one_le ha hx⟩

theorem sign_sparse {p e n : ℕ} [NeZero p] [NeZero n] (hp : p.Prime) (h5 : 5 ≤ p)
    (he : 0 < e) (ho : Odd n) (hc : Nat.Coprime (p^e) n) (H : ℝ → ℝ → ℝ)
    (hf : noMarks H) :
    signAvg (p^e*n) H = signAvg n (fun x y =>
      unitMass p * H x y + flatMass p * H (flatRatio p*x) (flatRatio p*y)) := by
  rw [sign_pow hp he hc]
  apply sign_congr ho
  intro x y hx hy
  simpa only [one_mul] using sparse_pair hp h5 he
    (fun a b => H (a*x) (b*y)) (noMarks_scale hf hx hy)

theorem sign_negative {n : ℕ} [NeZero n] (ho : Odd n)
    (ht : ∀ p ∈ n.primeFactors, 5 ≤ p) (H : ℝ → ℝ → ℝ) (hf : noMarks H)
    {A B : ℝ} (hB : 0 < B) (hne : A < B*(1-2*beta n))
    (hd : ∀ t : ℝ, 1 ≤ t → H t t ≤ A*t-B) :
    signAvg n H < 0 := by
  refine @odd_induction (fun m => ∀ [NeZero m], (∀ p ∈ m.primeFactors, 5 ≤ p) →
    ∀ G : ℝ → ℝ → ℝ, noMarks G → ∀ A B : ℝ, 0 < B → A < B*(1-2*beta m) →
    (∀ t : ℝ, 1 ≤ t → G t t ≤ A*t-B) → signAvg m G < 0) ?_ ?_
    n (NeZero.pos n) ho _ ht H hf A B hB hne hd
  · intro _ _ G _ X Y _ hxy hg
    rw [sign_one]
    simp [beta] at hxy
    linarith only [hxy,hg 1 le_rfl]
  intro p e m hp _ he hm hom hc ih _ hpr G hg X Y hy hxy hdg
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero m := ⟨hm.ne'⟩
  rw [Nat.primeFactors_mul (pow_ne_zero e hp.ne_zero) hm.ne',
    Nat.primeFactors_pow p he.ne',hp.primeFactors,Finset.singleton_union] at hpr
  have h5 := hpr p (Finset.mem_insert_self _ _)
  obtain ⟨hu,hv,hw⟩ := sparse_weights h5
  have hβ : 0 ≤ beta m := Finset.sum_nonneg (fun _ _ => sq_nonneg _)
  rw [show beta (p^e*m) = (1/(p:ℝ))^2 + beta m from prime_sum hp he hm hc _] at hxy
  rw [sign_sparse hp h5 he hom hc G hg]
  refine ih (fun q hq => hpr q (Finset.mem_insert_of_mem hq)) _ ?_ _ _
    (mul_pos (add_pos hu hv) hy) (sparse_decrease h5 hβ hy hxy) ?_
  · intro x y h
    have h' : G (flatRatio p*x) (flatRatio p*y) = 0 := by
      rw [mul_comm (flatRatio p),mul_comm (flatRatio p)]
      exact noMarks_scale hg hw hw x y h
    simp [hg x y h,h']
  · intro t ht'
    refine (add_le_add (mul_le_mul_of_nonneg_left (hdg t ht') hu.le)
      (mul_le_mul_of_nonneg_left
        (hdg (flatRatio p*t) (one_le_mul_of_one_le_of_one_le hw ht')) hv.le)).trans_eq ?_
    ring

end FareyProfile
#print axioms FareyProfile.sign_sparse
#print axioms FareyProfile.sign_negative
