import PrimeShift

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

open Filter Topology

theorem score_approach (B : ℕ) {x ε : ℝ} (hx : 19/2 < x) (he : 0 < ε)
    {G : ℝ → Prop} (hg : ∀ᶠ z in 𝓝 x, G z) :
    ∃ S : ℕ, 0 < S ∧ Odd S ∧ Squarefree S ∧ (∀ q ∈ S.primeFactors, B < q) ∧
      19/2 < swapScore S ∧ swapScore S < x ∧ beta S < ε ∧ G (swapScore S) := by
  obtain ⟨r,hr,hgr⟩ := Metric.eventually_nhds_iff.mp hg
  let l := max ((x+19/2)/2) (x-r)
  have hl : 19/2 < l := lt_max_of_lt_left (by linarith)
  have hu : l < x := max_lt (by linarith) (by linarith)
  obtain ⟨S,_,_,_,⟨hs,hos,ss,ps,ls,us,bs⟩,_⟩ :=
    swap_windows_general hl hu le_rfl (lt_add_one x) he B
  refine ⟨S,hs,hos,ss,fun q h => (le_max_left B 11).trans_lt (ps q h),hl.trans ls,us,bs,hgr ?_⟩
  have h : x-r < swapScore S := (le_max_right _ _).trans_lt ls
  rw [Real.dist_eq,abs_lt]
  constructor <;> linarith [show swapScore S < x from us]

theorem prime_target {p : ℕ} (hp : p.Prime) (hl : 19 ≤ p) :
    ∃ z : ℝ, 19/2 < z*baseWeight (1/(p:ℝ)) ∧ z*baseWeight (1/(p:ℝ)) < swapRoot ∧
      z < 12 ∧ foldPrime p (swapKernel z) 1 1 < 0 := by
  obtain ⟨z,h₁,h₂,h₃,h₄⟩ := target_prime hp hl
  refine ⟨z,h₁,h₂,h₃,?_⟩
  simpa only [foldPrime,kernel_diag,mul_one] using h₄

end FareyProfile
#print axioms FareyProfile.score_approach
#print axioms FareyProfile.prime_target
