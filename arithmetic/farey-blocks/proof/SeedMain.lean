import SeedCert
import Supply

/-! The fixed ten-prime prefix and its ten single deletions.
Every comparison here reduces to a theorem of the Lean kernel. -/
noncomputable section
namespace FareyProfile.Seed

private theorem prefix_primes : ∀ p ∈ mainSeed, Nat.Prime p ∧ 11 < p ∧ p < 10000000 := by
  norm_num [mainSeed]

private theorem prefix_valid : Valid mainSeed := by
  refine ⟨by decide, fun p hp => ?_⟩
  exact ⟨(prefix_primes p hp).1,(prefix_primes p hp).2.1⟩

private theorem prefix_floor : 82/100 ≤ floorDensity mainSeed.prod := by
  rw [floorDensity,prefix_valid.factors,List.prod_toFinset _ prefix_valid.nd]
  norm_num [mainSeed,baseWeight]

private theorem prefix_width :
    (83:ℝ)/100 ≤ (∏ p ∈ mainSeed.prod.primeFactors, (1-1/(p:ℝ))) := by
  rw [prefix_valid.factors,List.prod_toFinset _ prefix_valid.nd]
  norm_num [mainSeed]

set_option maxRecDepth 20000
set_option maxHeartbeats 8000000

theorem seed_line : lineTest (evaluate mainSeed 1 1) = true := by decide +kernel

theorem seed_cuts :
    (mainSeed.all fun p => cutTest (evaluate (mainSeed.erase p) 1 1)) = true := by
  decide +kernel

theorem large_ready (n : ℕ) (h : 11 ≤ n) : ∃ l : List ℕ, l.length = n ∧ Ready l := by
  obtain ⟨A,C,ha,ht,hs⟩ := line_spec prefix_valid rfl seed_line
  have hd (p : ℕ) (hp : p ∈ mainSeed) := cut_spec (prefix_valid.erase p) rfl
    (List.all_eq_true.mp seed_cuts p hp)
  have supply : ∀ x : ℝ, 10000000 ≤ x →
      ∃ p : ℕ, p.Prime ∧ x < (p:ℝ) ∧ (p:ℝ) ≤ 5*x/4 := by
    intro x hx
    apply prime_supply
    norm_num
    exact hx
  obtain ⟨l,hlen,hr⟩ := extend_seed supply prefix_valid (fun p hp => (prefix_primes p hp).2.2)
    (by decide) (by decide) prefix_floor prefix_width ha ht hs hd (n-10) (by omega)
  change l.length = 10 + (n-10) at hlen
  exact ⟨l,by omega,hr⟩

end FareyProfile.Seed
#print axioms FareyProfile.Seed.seed_line
#print axioms FareyProfile.Seed.seed_cuts
#print axioms FareyProfile.Seed.large_ready
