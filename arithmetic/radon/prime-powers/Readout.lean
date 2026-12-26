import Images
import RelationsNorm

/-! All linear identities among the actual score functions. -/
namespace PPR
open Matrix Finset
variable {p r s : ℕ} [NeZero p]

def readout (a : Key p r s → ℝ) (x : Image p r s) := ∑ i, a i * energy i x

private theorem weighted_row (a : Key p r s → ℝ) :
    (rows p r s)ᵀ *ᵥ a = ∑ i, a i • row i := by
  funext z
  simp only [mulVec,dotProduct,transpose_apply,rows,of_apply,Finset.sum_apply, Pi.smul_apply,smul_eq_mul]
  exact sum_congr rfl (fun _ _ => mul_comm _ _)

theorem weighted_energy (a : Key p r s → ℝ) :
    readout a = liftK ((rows p r s)ᵀ *ᵥ a) := by
  funext x
  simp only [readout,weighted_row,map_sum,map_smul,← expansion,Finset.sum_apply,Pi.smul_apply,smul_eq_mul]

theorem equal_readouts (a b : Key p r s → ℝ) :
    (∀ x : Binary p r s, readout a x.val = readout b x.val) ↔
      (rows p r s)ᵀ *ᵥ a = (rows p r s)ᵀ *ᵥ b := by
  rw [weighted_energy,weighted_energy]
  constructor
  · intro he
    apply sub_eq_zero.mp
    apply recover_binary
    · intro z
      simp only [weighted_row, Pi.sub_apply, Finset.sum_apply,Pi.smul_apply,row_even]
    intro x
    rw [map_sub,Pi.sub_apply,he x,sub_self]
  intro h x
  rw [h]
theorem all_dependencies (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (a : Key p r s → ℝ) :
    (∀ x : Binary p r s, readout a x.val = 0) ↔ projection p r s *ᵥ a = 0 := by
  have h := equal_readouts a 0
  rw [mulVec_zero,relation_test hp ho hs a] at h
  simpa [readout] using h

theorem all_real_dependencies (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (a : Key p r s → ℝ) :
    readout a = 0 ↔ projection p r s *ᵥ a = 0 := by
  constructor
  · intro h
    apply (all_dependencies hp ho hs a).mp
    simp [h]
  intro h
  rw [weighted_energy,(relation_test hp ho hs a).mpr h,map_zero]

theorem canonical_readout (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (a : Key p r s → ℝ) : readout (projection p r s *ᵥ a) = readout a := by
  rw [weighted_energy, weighted_energy,projection_preserves hp ho hs]

theorem least_norm (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (a b : Key p r s → ℝ) (h : ∀ x : Binary p r s, readout b x.val = readout a x.val) :
    let c := projection p r s *ᵥ a
    c ⬝ᵥ c ≤ b ⬝ᵥ b ∧ (b ⬝ᵥ b = c ⬝ᵥ c ↔ b = c) :=
  projection_minimal hp ho hs a b ((equal_readouts b a).mp h)
end PPR
