import Arithmetic
import Product

/-!
# Minimum feature count for exact linear recovery on a periodic square

`closed` uses only integer factorization, finite sums and products, and rational
arithmetic expressed in the reals. The base case `prime_identity` allows local
zero lag. `product_identity` uses induction on the side length. `exact_minimum`
covers all positive sides and every natural lag.
-/
noncomputable section
namespace CR

def closed (N a : ℕ) : ℝ :=
  if N ∣ a then 0 else
  factors zeroTerm N - factors (centerTerm a) N +
    (factors (layerTerm count a) N + factors (layerTerm signed a) N) / 2

def ProductIdentity (N a : ℕ) [NeZero N] :=
  let h : ZMod N := a
  ((B (0:ZMod N)).rank : ℝ) = factors zeroTerm N ∧
  ((center h).rank : ℝ) = factors (centerTerm a) N ∧
  ((B h).rank : ℝ) = factors (layerTerm count a) N ∧
  2*((symBank h).rank : ℝ) - (B h).rank = factors (layerTerm signed a) N

theorem product_identity (N a : ℕ) (hN : 1 < N) [inst : NeZero N] : ProductIdentity N a := by
  revert inst hN
  induction N using Nat.recOnPosPrimePosCoprime with
  | zero => intros; omega
  | one => intros; omega
  | prime_pow p n hp hn =>
    intro _ _
    have : NeZero p := ⟨hp.ne_zero⟩
    simp only [ProductIdentity,factors_pow _ hp hn]
    exact prime_identity hp hn a
  | coprime m n hm hn hc im inn =>
    intro _ _
    have : NeZero m := ⟨by omega⟩
    have : NeZero n := ⟨by omega⟩
    obtain ⟨zm,cm,bm,sm⟩ := im hm
    obtain ⟨zn,cn,bn,sn⟩ := inn hn
    simp only [ProductIdentity, factors_mul _ hm hn hc, ← zm, ← zn, ← cm, ← cn, ← bm, ← bn,
      ← sm, ← sn,zero_split hc,center_split hc,unsigned_split hc,Nat.cast_mul,
      map_natCast,Prod.fst_natCast,Prod.snd_natCast,true_and]
    have d := double_signed_split hc (a:ZMod (m*n))
    simp only [map_natCast,Prod.fst_natCast,Prod.snd_natCast] at d
    linarith

theorem closed_rank (N a : ℕ) [NeZero N] :
    ((kernels (a : ZMod N)).rank : ℝ) = closed N a := by
  unfold closed
  split
  next ha =>
    rw [(ZMod.natCast_eq_zero_iff a N).mpr ha,zero_rank,Nat.cast_zero]
  next ha =>
    have hh := mt (ZMod.natCast_eq_zero_iff a N).mp ha
    have hN : 1 < N := by
      have hn := NeZero.ne N
      by_contra hi
      exact ha (by rw [show N=1 by omega]; exact one_dvd _)
    obtain ⟨z,c,b,s⟩ := product_identity N a hN
    have r : ((kernels (a:ZMod N)).rank : ℝ) + (center (a:ZMod N)).rank =
        (B (0:ZMod N)).rank + ((symBank (a:ZMod N)).rank : ℝ) := by
      exact_mod_cast rank_balance hh
    rw [← z,← c,← b,← s]
    linarith

/-- The formula is an integer and is simultaneously optimal in all four models. -/
theorem exact_minimum (N a : ℕ) [NeZero N] :
    ∃ k : ℕ, (k : ℝ) = closed N a ∧ AllMinima (a : ZMod N) k :=
  ⟨_,closed_rank N a,all_of_rank rfl⟩

end CR
#print axioms CR.prime_identity
#print axioms CR.product_identity
#print axioms CR.closed_rank
#print axioms CR.exact_minimum
