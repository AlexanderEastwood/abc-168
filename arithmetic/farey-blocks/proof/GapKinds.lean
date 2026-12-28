import GapDef

noncomputable section
namespace FareyProfile.Seed

def Free (R : ℕ) : Prop :=
  ¬ 13 ∣ R ∧ ¬ 17 ∣ R ∧ ¬ (19*23) ∣ R ∧ ¬ (19*29) ∣ R ∧ ¬ (19*31) ∣ R

def SignBlock (R : ℕ) : Prop :=
  ∀ z : ℝ, 19/2 < z → z < 12 → 0 ≤ H R z

def MinimalSign (R : ℕ) : Prop :=
  1 < R ∧ Squarefree R ∧ (∀ p ∈ R.primeFactors, 11 < p) ∧
    SignBlock R ∧ ∀ D : ℕ, 1 < D → D ∣ R → D ≠ R → ¬ SignBlock D

end FareyProfile.Seed
