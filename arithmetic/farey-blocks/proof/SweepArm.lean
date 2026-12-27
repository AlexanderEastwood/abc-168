import SweepThree

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

def wideArm (p q : ℕ) (z x y : ℝ) :=
  (1/((p:ℝ)^6-(p:ℝ)^4)) *
    (unitMass q * innerTent p z x y +
      flatMass q * innerTent p z (flatRatio q*x) (flatRatio q*y))

theorem arm_diag (p q : ℕ) (z t : ℝ) : wideArm p q z t t = swapArm p q z t := by
  rw [wideArm,inner_diag,inner_diag]
  rfl

theorem arm_zero {p q : ℕ} {z : ℝ} (hp : 2 < p) (hq : 5 ≤ q) (hz : z ≤ 12) :
    noMarks (wideArm p q z) := by
  have hi := inner_no_marks (show (2:ℝ) < p by exact_mod_cast hp) hz
  intro x y h
  have hw := (sparse_weights hq).2.2
  have hx : x ≤ flatRatio q*x := le_mul_of_one_le_left
    (by rcases h with h|h <;> linarith [h.1,h.2]) hw
  have hy : y ≤ flatRatio q*y := le_mul_of_one_le_left
    (by rcases h with h|h <;> linarith [h.1,h.2]) hw
  have h' : 2 ≤ flatRatio q*x ∧ 1 ≤ flatRatio q*y ∨ 2 ≤ flatRatio q*y ∧ 1 ≤ flatRatio q*x := by
    rcases h with h|h
    · exact Or.inl ⟨h.1.trans hx,h.2.trans hy⟩
    exact Or.inr ⟨h.1.trans hy,h.2.trans hx⟩
  simp only [wideArm,hi x y h,hi _ _ h',mul_zero,add_zero]

theorem arm_lift {p q T : ℕ} [NeZero p] [NeZero q] [NeZero T]
    (hp : p.Prime) (hp' : 2 < p) (hq : q.Prime) (hq' : 5 ≤ q)
    (ho : Odd T) (hc : p.Coprime (3*(q^6*T))) (h3 : Nat.Coprime 3 (q^6*T))
    (hqt : Nat.Coprime (q^6) T)
    (hz : 2/floorDensity (p^6*(3*(q^6*T))) ≤ 12) :
    let F := floorDensity (p^6*(3*(q^6*T)))
    walk3 (p^7*(3*(q^6*T))) - walk3 (p^6*(3*(q^6*T))) =
      F*(3/8) * signAvg T (wideArm p q (2/F)) := by
  intro F
  have hodd := ((hq.odd_of_ne_two (by omega)).pow (n:=6)).mul ho
  have hpr : (2:ℝ) < p := by exact_mod_cast hp'
  have ho' := (by decide : Odd 3).mul hodd
  rw [six_lift hp hp' hc ho',sign_at_three hodd h3 hpr hz,
    sign_sparse hq hq' (by decide) ho hqt _ (inner_no_marks hpr hz)]
  unfold wideArm
  rw [← sign_smul]
  unfold F
  ring

end FareyProfile
#print axioms FareyProfile.arm_diag
#print axioms FareyProfile.arm_zero
#print axioms FareyProfile.arm_lift
