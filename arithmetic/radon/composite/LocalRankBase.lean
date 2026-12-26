import LocalTrace
import LocalMean
import LocalChain
import LocalProject
import Split

/-! Arithmetic ranks of local supports. The trace of the signed action
is the difference between the even and odd dimensions. -/

noncomputable section
namespace CR
open Matrix Finset

variable {p n r : ℕ} [NeZero p]

theorem local_zero (hp : p.Prime) (hn : 0 < n) :
    ((B (0 : ZMod (p^n))).rank : ℝ) = count p n n 0 := by
  have m : Support (mean (p^n)) (mean (p^n)) := ⟨mean_idem _,1,Matrix.mul_one _⟩
  have h : (B (0 : ZMod (p^n))).rank = (mean (p^n)).rank := by
    rw [Matrix.rank,Matrix.rank,span_zero]
  rw [h,m.rank_trace,mean_E p hn]
  exact avg_trace hp hn (Nat.zero_le _) le_rfl

theorem local_support_of_expansion (hp : p.Prime) (hn : 0 < n) (hr : r < n)
    (h : ZMod (p^n)) (α β : ℕ → ℝ)
    (ha : ∀ i ∈ Icc 0 (r+1), 0 < α i) (hb : ∀ i ∈ Icc (r+1) n, 0 < β i)
    (he : B h * (B h)ᵀ =
      (∑ i ∈ Icc 0 (r+1), α i • E p n i) +
        ∑ i ∈ Icc (r+1) n, β i • (Q p n r i - P p n r i)) :
    Support (B h) (localProj (r+1) n (E p n) (P p n r) (Q p n r)) :=
  ((chain hp hn hr).support α β ha hb he).of_gram

namespace Support
variable {h : ZMod (p^n)}

theorem raw_count (hp : p.Prime) (hn : 0 < n) (hr : r < n)
    (u : Support (B h) (localProj (r+1) n (E p n) (P p n r) (Q p n r))) :
    ((B h).rank : ℝ) = count p n (r+1) 0 +
      ∑ k ∈ Icc (r+1) n, (count p n k (k-r) - count p n k (k-(r+1))) := by
  rw [u.rank_local,E,avg_trace hp hn (Nat.zero_le _) hr]
  congr 1
  apply Finset.sum_congr rfl
  intro k hk
  have hkn := (mem_Icc.mp hk).2
  rw [Q,P,avg_trace hp hn (Nat.sub_le k r) hkn,avg_trace hp hn (Nat.sub_le k (r+1)) hkn]

theorem signed_count (hp : p.Prime) (hn : 0 < n) (hr : r < n)
    (u : Support (B h) (localProj (r+1) n (E p n) (P p n r) (Q p n r))) :
    2 * ((symBank h).rank : ℝ) - (B h).rank = count p n (r+1) 0 +
      ∑ k ∈ Icc (r+1) n, (signed p n k (k-r) - signed p n k (k-(r+1))) := by
  rw [sym_eq, u.signed_local (flip_invol _) (perm_B (-1) h) (flip_E hp hn hr),
    E,avg_trace hp hn (Nat.zero_le _) hr]
  congr 1
  apply Finset.sum_congr rfl
  intro k hk
  have hkn := (mem_Icc.mp hk).2
  rw [Q,P,flip_trace hp hn (Nat.sub_le k r) hkn,flip_trace hp hn (Nat.sub_le k (r+1)) hkn]

theorem center_count (hp : p.Prime) (hn : 0 < n) (hr : r < n)
    (u : Support (B h) (localProj (r+1) n (E p n) (P p n r) (Q p n r))) :
    ((center h).rank : ℝ) = count p n (r+1) 0 := by
  have a : mean (p^n) * E p n (r+1) = E p n (r+1) := mean_avg hp hn (Nat.zero_le _) hr
  have d : ∀ k ∈ Icc (r+1) n, mean (p^n) * P p n r k = mean (p^n) * Q p n r k := by
    intro k hk
    have hkn := (mem_Icc.mp hk).2
    rw [P,Q,mean_avg hp hn (Nat.sub_le k (r+1)) hkn,mean_avg hp hn (Nat.sub_le k r) hkn]
  rw [center,(u.mean_local (chain hp hn hr) a d).rank_trace]
  exact avg_trace hp hn (Nat.zero_le _) hr

end Support
end CR
