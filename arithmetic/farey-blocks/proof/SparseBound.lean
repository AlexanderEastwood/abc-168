import SparsePair

/-! The excess of the flat-weighted first moment over the surviving
mass can be absorbed by twice the squared reciprocal of the prime. -/
noncomputable section
namespace FareyProfile

theorem sparse_weights {p : ℕ} (h5 : 5 ≤ p) :
    0 < unitMass p ∧ 0 < flatMass p ∧ 1 ≤ flatRatio p := by
  have hx : (5:ℝ) ≤ p := by exact_mod_cast h5
  have hp : 0 < (p:ℝ) := by linarith
  refine ⟨div_pos (mul_pos hp (by linarith)) (by nlinarith),by unfold flatMass; positivity,?_⟩
  rw [flatRatio,le_div_iff₀ (by linarith : 0 < (p:ℝ)-1)]
  linarith

theorem sparse_decrease {p : ℕ} (h5 : 5 ≤ p) {A B β : ℝ} (hb : 0 ≤ β)
    (hB : 0 < B) (ht : A < B * (1-2*((1/(p:ℝ))^2+β))) :
    (unitMass p + flatMass p * flatRatio p)*A <
      ((unitMass p + flatMass p)*B)*(1-2*β) := by
  have hx : (5:ℝ) ≤ p := by exact_mod_cast h5
  have hp : 0 < (p:ℝ) := by linarith
  have h1 : 0 < (p:ℝ)-1 := by linarith
  have h2 : 0 < (p:ℝ)^2-1 := by nlinarith
  let D := unitMass p + flatMass p * flatRatio p
  let E := unitMass p + flatMass p
  have hD : D = (p:ℝ)*(p-2)/((p:ℝ)^2-1) := by
    unfold D unitMass flatMass flatRatio
    field_simp
    ring
  have hd : D-E = 1/((p:ℝ)^2-1) := by
    rw [hD]
    unfold E unitMass flatMass
    field_simp
    ring
  have hpos : 0 < D := hD.symm ▸ div_pos (mul_pos hp (by linarith)) h2
  have hle : D-E ≤ 2*(1/(p:ℝ))^2*D := by
    rw [hd,hD]
    field_simp
    nlinarith
  have he : 0 ≤ D-E := by rw [hd]; positivity
  have h : D * (1-2*((1/(p:ℝ))^2+β)) ≤ E * (1-2*β) := by
    linarith only [hle,mul_nonneg hb he]
  refine (mul_lt_mul_of_pos_left ht hpos).trans_le ?_
  rw [mul_left_comm D, mul_comm (unitMass p + flatMass p) B, mul_assoc B]
  exact mul_le_mul_of_nonneg_left h hB.le

end FareyProfile
#print axioms FareyProfile.sparse_weights
#print axioms FareyProfile.sparse_decrease
