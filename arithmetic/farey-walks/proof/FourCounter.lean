import FourProduct
import FourEvent
import PoissonLimitExistence
import PoissonLimitTail

/-! A large sum of prime reciprocals alone cannot force the fourth-step
distance to vanish. Retain the factor 3 and ignore all other coordinates
in the witness event. This event is invariant under the joint sign. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk

theorem fixed_three_lower {m : ℕ} [NeZero m] (hc : Nat.Coprime 3 m) :
    1/108 ≤ tv (fun y => (step (3*m) ^ 4) (base (3*m)) y)
      (fun _ => 1/(Fintype.card (Vertex (3*m)):ℝ)) := by
  have hm := Nat.pos_of_ne_zero (NeZero.ne m)
  have h3 : Witness 3 (stay 3) (moved 3) ((1/3)^2) := by
    have h := local_event (by decide : Nat.Prime 3) (by decide : 0 < 1) (by decide)
    simp only [Nat.cast_ofNat] at h
    unfold Witness stay moved
    push_cast
    exact h
  have htr : Witness m 1 1 (tv (fourMass (n:=m)) (fun _ => uniformWeight m)) := by
    refine ⟨le_rfl,fun _ => True,inferInstance,fun _ => Iff.rfl,?_,?_⟩
    · simpa only [Fourth.mass, ite_true] using stat_sum m
    · simpa only [Fourth.mass, ite_true] using four_sum m
  obtain ⟨h,g,d,hg,hu,hv⟩ := witness_join hc h3 htr
  let : DecidablePred g := d
  have hlow := (four_projection (by omega : 2 < 3*m) h g hg hu hv).1
  norm_num [stay,moved,Fourth.loss] at hlow
  simpa only [one_div] using hlow

theorem fixed_three_counter (A : ℝ) :
    ∃ n : ℕ, ∃ _ : NeZero n, 2 < n ∧ Odd n ∧ 3 ∣ n ∧ A < alpha n ∧
      1/108 ≤ tv (fun y => (step n ^ 4) (base n) y)
        (fun _ => 1/(Fintype.card (Vertex n):ℝ)) := by
  obtain ⟨m,hm,ho,ha,hb⟩ := transition_modulus (max A 0) (1/9) (le_max_right _ _) (by norm_num)
  let : NeZero m := ⟨by omega⟩
  have hpr : Nat.Prime 3 := by decide
  have hc : Nat.Coprime 3 m := by
    apply hpr.coprime_iff_not_dvd.mpr
    intro hd
    have h := beta_term (Nat.mem_primeFactors.mpr ⟨hpr,hd,(by omega : m ≠ 0)⟩)
    norm_num at h
    linarith
  have hsum := prime_sum hpr (by decide : 0 < 1) (by omega : 0 < m)
    (by simpa using hc) (fun p => 1 / (p:ℝ))
  simp only [pow_one,Nat.cast_ofNat] at hsum
  refine ⟨3*m,inferInstance,by omega,(by decide : Odd 3).mul ho,dvd_mul_right _ _,?_,
    fixed_three_lower hc⟩
  change alpha (3*m) = 1/3 + alpha m at hsum
  linarith [le_max_left A 0]

end FareyProfile
#print axioms FareyProfile.fixed_three_lower
#print axioms FareyProfile.fixed_three_counter
