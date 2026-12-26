import Types
/-! A concrete choice of raw scores for the recursive decoder.
Within each base direction, lift zero keeps all lag classes.
Each other lift omits one representative of every non-reference
class at the level where that lift first appears. -/
namespace PPR
def keep {p r s : ℕ} (i : Key p r s) : Prop :=
  i.1.2.val = 0 ∨ (i.2.1.val = 0 ∧ i.2.2.val = 0) ∨
    p^(Nat.log p i.1.2.val) ≤ i.2.2.val

instance {p r s : ℕ} (i : Key p r s) : Decidable (keep i) := by
  unfold keep
  infer_instance

abbrev Retained (p r s : ℕ) := {i : Key p r s // keep i}
end PPR
