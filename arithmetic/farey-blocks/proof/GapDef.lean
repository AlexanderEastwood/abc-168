import ArbitraryBlocks
import PairDecision

/-! Two notions of minimality for the same pair of walks. -/
noncomputable section
namespace FareyProfile.Seed

/-- Even vacuous obstructions are allowed here. The empty block is excluded. -/
def MinimalAt (R B : ℕ) : Prop :=
  1 < R ∧ Squarefree R ∧ (∀ p ∈ R.primeFactors, 11 < p) ∧
  ¬ blockReversal R B ∧ ∀ D : ℕ, 1 < D → D ∣ R → D ≠ R → blockReversal D B

/-- The same block works beyond every cutoff, with an actual full-block
comparison and a strict final sign on every allowed comparison. -/
def Strong (R : ℕ) : Prop :=
  (∀ B, MinimalAt R B) ∧ ∀ B : ℕ, (∀ S, Allowed R S B → 0 < swapGap (R*S)) ∧
    ∃ S, Allowed R S B ∧ 0 < swapGap S ∧ 0 < swapGap (R*S)
end FareyProfile.Seed
