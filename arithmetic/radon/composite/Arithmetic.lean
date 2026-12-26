import LocalRank
import Combine

/-! Matrix-free data for each exact prime power dividing the side length. -/
noncomputable section
namespace CR
open Finset
variable {p n : ℕ}

def depth (a p n : ℕ) := ((p^n).gcd a).factorization p
def zeroTerm (p n : ℕ) := count p n n 0
def centerTerm (a p n : ℕ) := count p n (min n (depth a p n + 1)) 0

def layerTerm (L : ℕ → ℕ → ℕ → ℕ → ℝ) (a p n : ℕ) :=
  let r := depth a p n
  centerTerm a p n + ∑ k ∈ Icc (r+1) n, (L p n k (k-r) - L p n k (k-(r+1)))

def IdentityAt (a p n : ℕ) [NeZero p] :=
  let h : ZMod (p^n) := a
  ((B (0:ZMod (p^n))).rank : ℝ) = zeroTerm p n ∧
  ((center h).rank : ℝ) = centerTerm a p n ∧
  ((B h).rank : ℝ) = layerTerm count a p n ∧
  2*((symBank h).rank : ℝ) - (B h).rank = layerTerm signed a p n

theorem prime_identity [NeZero p] (hp : p.Prime) (hn : 0<n) (a : ℕ) :
    IdentityAt a p n := by
  obtain ⟨r,hr,hg⟩ := gcd_power hp (m:=n) rfl a
  have hd : depth a p n = r := by simp [depth,hg,hp.factorization_pow]
  have hg' : (p^n).gcd (a:ZMod (p^n)).val = p^r := by
    rw [ZMod.val_natCast,← hg,Nat.gcd_comm (p^n) (a % p^n)]
    exact (Nat.gcd_rec (p^n) a).symm
  refine ⟨local_zero hp hn,?_⟩
  rcases hr.eq_or_lt with h | h
  · have hz : (a : ZMod (p^n)) = 0 := (ZMod.natCast_eq_zero_iff a _).mpr
      ((hg.trans (by rw [h])).symm ▸ Nat.gcd_dvd_right (p^n) a)
    simp only [hz,sym_zero,center,mean_zero,local_zero hp hn,layerTerm,centerTerm,hd,h,
      min_eq_left (Nat.le_succ _),Icc_eq_empty_of_lt (Nat.lt_succ_self _),sum_empty,add_zero,
      true_and]
    ring
  · simp only [layerTerm,centerTerm,hd,min_eq_right (show r+1 ≤ n from h)]
    exact ⟨local_center hp hn h _ hg',local_raw hp hn h _ hg', local_signed hp hn h _ hg'⟩
end CR
