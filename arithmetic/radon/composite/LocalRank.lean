import LocalRankBase
import LocalExpansion

/-!
# Local rank identities, including binary prime powers

The lag valuation is r < n. Keep the unsigned rank and the trace of the
simultaneous sign change separate so that products retain odd-odd terms.
-/

noncomputable section
namespace CR
open Matrix Finset
variable {p n r : ℕ} [NeZero p]

theorem local_support (hp : p.Prime) (hn : 0 < n) (hr : r < n)
    (h : ZMod (p^n)) (hg : (p^n).gcd h.val = p^r) :
    Support (B h) (localProj (r+1) n (E p n) (P p n r) (Q p n r)) :=
  local_support_of_expansion hp hn hr h (alpha p n r) (beta p n r)
    (fun _ hk => alpha_pos hp hn hr hk) (fun k _ => beta_pos hp n r k)
    (expansion hp hn hr h hg)

theorem local_raw (hp : p.Prime) (hn : 0 < n) (hr : r < n)
    (h : ZMod (p^n)) (hg : (p^n).gcd h.val = p^r) :
    ((B h).rank : ℝ) = count p n (r+1) 0 +
      ∑ k ∈ Icc (r+1) n, (count p n k (k-r) - count p n k (k-(r+1))) :=
  (local_support hp hn hr h hg).raw_count hp hn hr

theorem local_signed (hp : p.Prime) (hn : 0 < n) (hr : r < n)
    (h : ZMod (p^n)) (hg : (p^n).gcd h.val = p^r) :
    2 * ((symBank h).rank : ℝ) - (B h).rank = count p n (r+1) 0 +
      ∑ k ∈ Icc (r+1) n, (signed p n k (k-r) - signed p n k (k-(r+1))) :=
  (local_support hp hn hr h hg).signed_count hp hn hr

theorem local_center (hp : p.Prime) (hn : 0 < n) (hr : r < n)
    (h : ZMod (p^n)) (hg : (p^n).gcd h.val = p^r) :
    ((center h).rank : ℝ) = count p n (r+1) 0 :=
  (local_support hp hn hr h hg).center_count hp hn hr

theorem local_kernel (hp : p.Prime) (hn : 0 < n) (hr : r < n)
    (h : ZMod (p^n)) (hg : (p^n).gcd h.val = p^r) :
    ((kernels h).rank : ℝ) = count p n n 0 +
      ((∑ k ∈ Icc (r+1) n, (count p n k (k-r) - count p n k (k-(r+1)))) +
       (∑ k ∈ Icc (r+1) n, (signed p n k (k-r) - signed p n k (k-(r+1))))) / 2 := by
  have hh : h ≠ 0 := by
    rintro rfl
    rw [ZMod.val_zero,Nat.gcd_zero_right] at hg
    exact (pow_lt_pow_right₀ hp.one_lt hr).ne hg.symm
  have e : ((kernels h).rank : ℝ) + (center h).rank =
      (B (0:ZMod (p^n))).rank + ((symBank h).rank : ℝ) := by exact_mod_cast rank_balance hh
  have s := local_signed hp hn hr h hg
  rw [local_center hp hn hr h hg,local_zero hp hn] at e
  rw [local_raw hp hn hr h hg] at s
  linear_combination e + s / 2

end CR

#print axioms CR.local_raw
#print axioms CR.local_signed
#print axioms CR.local_center
#print axioms CR.local_zero
#print axioms CR.local_kernel
