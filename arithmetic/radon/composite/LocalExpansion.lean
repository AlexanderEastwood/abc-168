import LocalGram

/-! Normalize each increment by the size of its equivalence class. -/
noncomputable section
namespace CR
open Matrix Finset
variable {p n r k : ℕ}

def beta (p n r k : ℕ) := (p:ℝ)^k * size p n k (k-r)
def delta (p n r k : ℕ) := (if k = 0 then 0 else (p:ℝ)^(k-1)) * size p n k (k-(r+1))
def alpha (p n r k : ℕ) := beta p n r k - delta p n r k

theorem beta_pos (hp : p.Prime) (n r k : ℕ) : 0 < beta p n r k :=
  mul_pos (pow_pos (by exact_mod_cast hp.pos) _) (sz_pos hp.one_lt _ _ _)

private theorem scaled_avg (hp : p.Prime) (n k j : ℕ) (x : ℝ) (v w : Normal (p^n)) :
    ((x * size p n k j) • avg p n k j) v w = if closeAt p k j v w then x else 0 := by
  simp only [Matrix.smul_apply,smul_eq_mul,avg,of_apply]
  split
  · rw [mul_assoc,mul_inv_cancel₀ (sz_pos hp.one_lt n k j).ne',mul_one]
  · simp

theorem step_identity (hp : p.Prime) (n r k : ℕ) :
    step p n r k = alpha p n r k • P p n r k + beta p n r k • (Q p n r k - P p n r k) := by
  unfold alpha
  rw [sub_smul,smul_sub,show ∀ a b c : Operator (p^n), a-b+(c-a) = c-b by intros; abel]
  ext v w
  simp only [beta,delta,P,Q,Matrix.sub_apply,scaled_avg hp,step,of_apply,scalar,closeAt,
    show k-1-r=k-(r+1) by omega]
  by_cases d : p^k ∣ (det v.val w.val).val
  · by_cases h : k=0 <;> simp [d,h]
  · simp [d]

theorem alpha_pos (hp : p.Prime) (hn : 0 < n) (_hr : r < n)
    (hk : k ∈ Icc 0 (r+1)) : 0 < alpha p n r k := by
  have hp' : 1 < (p:ℝ) := by exact_mod_cast hp.one_lt
  have hl := (mem_Icc.mp hk).2
  unfold alpha delta
  by_cases hz : k = 0
  · simpa [hz] using beta_pos hp n r 0
  · rw [ite_eq_right hz]
    by_cases h : k ≤ r
    · unfold beta
      rw [Nat.sub_eq_zero_of_le h,Nat.sub_eq_zero_of_le hl,← sub_mul]
      exact mul_pos (sub_pos.mpr (pow_lt_pow_right₀ hp' (by omega))) (sz_pos hp.one_lt _ _ _)
    · have hkn : k-1 = r := by omega
      unfold beta
      simp only [size,ite_eq_right (show k≠0 by omega),Nat.sub_eq_zero_of_le hl,ite_true,
        show k-r=1 by omega,one_ne_zero,ite_false,Nat.totient_prime_pow hp hn]
      rw [Nat.cast_mul,Nat.cast_pow,Nat.cast_sub hp.one_le,Nat.cast_one,hkn,show k=r+1 by omega,pow_succ]
      ring_nf
      positivity


theorem alpha_vanish (hn : k ≤ n) (hk : r+1 < k) (p : ℕ) : alpha p n r k = 0 := by
  unfold alpha beta delta
  simp only [size,ite_eq_right (show k≠0 by omega),ite_eq_right (show k-r≠0 by omega),
    ite_eq_right (show k-(r+1)≠0 by omega),show n-(k-(r+1))=n-(k-r)+1 by omega,pow_succ]
  rw [show (p:ℝ)^k=(p:ℝ)^(k-1)*p from by rw [← pow_succ,Nat.sub_add_cancel (by omega : 1 ≤ k)]]
  ring

theorem expansion [NeZero p] (hp : p.Prime) (_hn : 0 < n) (hr : r < n)
    (h : ZMod (p^n)) (hg : (p^n).gcd h.val = p^r) :
    B h * (B h)ᵀ = (∑ k ∈ Icc 0 (r+1), alpha p n r k • E p n k) +
      ∑ k ∈ Icc (r+1) n, beta p n r k • (Q p n r k - P p n r k) := by
  rw [gram_steps hp h hg]
  simp_rw [step_identity hp,Finset.sum_add_distrib]
  congr 1
  · rw [← Finset.sum_subset (f := fun i => alpha p n r i • P p n r i) (show Icc 0 (r+1) ⊆ Icc 0 n from by
      intro i hi; exact mem_Icc.mpr ⟨Nat.zero_le _,(mem_Icc.mp hi).2.trans hr⟩) (by
      intro i hi hj
      rw [alpha_vanish (mem_Icc.mp hi).2 (by simp at hj; omega),zero_smul])]
    apply sum_congr rfl
    intro k hk
    simp [P,E,Nat.sub_eq_zero_of_le (mem_Icc.mp hk).2]
  · symm
    apply sum_subset
    · intro i h; exact mem_Icc.mpr ⟨Nat.zero_le _,(mem_Icc.mp h).2⟩
    intro i hi hj
    have hl : i ≤ r := by simp only [mem_Icc] at hi hj; omega
    simp [Q,P,Nat.sub_eq_zero_of_le hl,Nat.sub_eq_zero_of_le (show i≤r+1 by omega)]
end CR
