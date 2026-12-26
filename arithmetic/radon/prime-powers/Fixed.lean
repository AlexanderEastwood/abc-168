import Readout

/-! Every attainable score vector belongs to the projected subspace. -/
namespace PPR
open Matrix

theorem fixes_scores {p r s : ℕ} [NeZero p] (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (x : Image p r s) :
    projection p r s *ᵥ (fun i => energy i x) = (fun i => energy i x) := by
  let E : Key p r s → ℝ := fun i => energy i x
  have h (a : Key p r s → ℝ) : a ⬝ᵥ (projection p r s *ᵥ E) = a ⬝ᵥ E := by
    rw [← projection_adjoint]
    exact congrFun (canonical_readout hp ho hs a) x
  funext i
  simpa [E,dotProduct,Pi.single_apply,ite_mul] using h (Pi.single i 1)

end PPR
