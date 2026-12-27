import StrictWindows
import SingleCross

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

def regularSwap (T : ℕ) :=
  0 < T ∧ Odd T ∧ Squarefree T ∧ (∀ p ∈ T.primeFactors, 11 < p) ∧
  19/2 < swapScore T ∧ swapScore T < 12 ∧ retainedPair T

theorem single_near {P : ℕ} (hp : P.Prime) (hl : 10000 ≤ P) :
    ∃ S : ℕ, (∀ q ∈ S.primeFactors, P < q) ∧ regularSwap S ∧ regularSwap (P*S) ∧
      0 < swapGap S ∧ swapGap S < 5/(P:ℝ) ∧ -(5/(P:ℝ)) < swapGap (P*S) ∧ swapGap (P*S) < 0 := by
  obtain ⟨S,⟨hs,hos,ss,ps,ls,us,bs⟩,ht,hot,st,pt,lt,ut,bt⟩ := single_window hp hl
  have hr : 0 < 5/(P:ℝ) := by positivity
  have hr' : 5/(P:ℝ) < 1/100 := by
    rw [div_lt_iff₀ (by positivity : 0 < (P:ℝ))]
    linarith only [show (10000:ℝ) ≤ P by exact_mod_cast hl]
  have pts : ∀ q ∈ S.primeFactors, 11 < q :=
    fun q h => lt_trans (by omega : 11 < P) (ps q h)
  obtain ⟨rs,gs,gs'⟩ := strict_before hs hos ss pts hr hr' bs ls us
  obtain ⟨rt,gt,gt'⟩ := strict_after ht hot st pt hr hr' bt lt ut
  obtain ⟨hlr,hur⟩ := swap_root_bounds
  refine ⟨S,ps,⟨hs,hos,ss,pts,?_,?_,rs⟩,⟨ht,hot,st,pt,?_,?_,rt⟩,gs,gs',gt,gt'⟩
  all_goals unfold swapScore; linarith

theorem arbitrarily_close_reversal (B : ℕ) {ε : ℝ} (hε : 0 < ε) :
    ∃ P S : ℕ, P.Prime ∧ B < P ∧ (∀ q ∈ S.primeFactors, P < q) ∧
      regularSwap S ∧ regularSwap (P*S) ∧
      0 < swapGap S ∧ swapGap S < ε ∧ -ε < swapGap (P*S) ∧ swapGap (P*S) < 0 := by
  obtain ⟨a,ha⟩ := exists_nat_gt (5/ε)
  obtain ⟨P,hP,hp⟩ := Nat.exists_infinite_primes (10000+B+a)
  have hp0 : 0 < P := hp.pos
  have h : 5/(P:ℝ) < ε := by
    have h' := ha.trans_le (show (a:ℝ) ≤ P by exact_mod_cast (show a ≤ P by omega))
    rwa [div_lt_iff₀ hε,mul_comm,← div_lt_iff₀ (by positivity : 0 < (P:ℝ))] at h'
  obtain ⟨S,ps,rs,rt,gs,gs',gt,gt'⟩ := single_near hp (by omega)
  exact ⟨P,S,hp,by omega,ps,rs,rt,gs,gs'.trans h,(neg_lt_neg h).trans gt,gt'⟩

end FareyProfile
#print axioms FareyProfile.single_near
#print axioms FareyProfile.arbitrarily_close_reversal

