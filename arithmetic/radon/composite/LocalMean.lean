import LocalChain

/-! Averaging over units forgets the scalar depth while retaining
the full directional resolution of a local average. -/

noncomputable section
namespace CR
open Matrix Finset
variable {p n k j : ℕ} [NeZero p]

theorem mean_E (p : ℕ) [NeZero p] (hn : 1 ≤ n) : mean (p^n) = E p n n := by
  ext v w
  have hv : p^n ∣ (det v.val w.val).val ↔ det w.val v.val = 0 := by
    rw [← ZMod.natCast_eq_zero_iff,ZMod.natCast_zmod_val]
    unfold det
    constructor <;> intro h <;> linear_combination -h
  rw [mean_apply]
  simp [E,avg,closeAt,hv,size,show n ≠ 0 by omega,ZMod.card_units_eq_totient,mul_ite]

private theorem mean_rows (hjk : j ≤ k) (hkn : k ≤ n) (v w : Normal (p^n))
    (e : closeAt p k 0 v w) (z : Normal (p^n)) :
    (mean (p^n) * avg p n k j) v z = (mean (p^n) * avg p n k j) w z := by
  obtain ⟨a,ha⟩ := (Layer.direction hkn v w).mp e.1
  rw [mean, Matrix.smul_mul, Matrix.sum_mul]
  simp only [Matrix.smul_apply,Matrix.sum_apply,perm_apply]
  congr 1
  rw [← Equiv.sum_comp (Equiv.mulRight a)]
  apply sum_congr rfl
  intro u _
  have h := Layer.act_eq ha u
  rw [act_mul] at h
  exact (Layer.row_eq hkn hjk (Layer.agree hjk h) z).symm

theorem mean_avg (hp : p.Prime) (hn : 1 ≤ n) (hjk : j ≤ k) (hkn : k ≤ n) :
    mean (p^n) * avg p n k j = E p n k := by
  have H : E p n k * mean (p^n) = E p n k := by
    rw [mean_E p hn]
    exact (avg_coarse hp hn (Nat.zero_le _) le_rfl (Nat.zero_le _) hkn le_rfl).1
  have G : E p n k * avg p n k j = E p n k :=
    (avg_coarse hp hn hjk hkn (Nat.zero_le _) le_rfl (Nat.zero_le _)).1
  have T : E p n k * (mean (p^n) * avg p n k j) = mean (p^n) * avg p n k j :=
    avg_fix hp hn (Nat.zero_le k) hkn _ (mean_rows hjk hkn)
  rw [← T,← Matrix.mul_assoc,H,G]

theorem flip_E (hp : p.Prime) (hn : 1 ≤ n) (hkn : k ≤ n) :
    flip (p^n) * E p n k = E p n k := by
  have h : mean (p^n) * E p n k = E p n k := mean_avg hp hn (Nat.zero_le _) hkn
  calc
    _ = flip (p^n) * (mean (p^n) * E p n k) := by rw [h]
    _ = E p n k := by rw [← Matrix.mul_assoc,flip,perm_mean,h]

end CR
#print axioms CR.mean_E
#print axioms CR.mean_avg
#print axioms CR.flip_E
