import GapGlue
import RoughNet

/-! The product over distinct prime divisors bounds every oriented
three-digit density below, irrespective of the exponents. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits

private theorem floor_split {l m : ℕ} [NeZero l] [NeZero m] (c : l.Coprime m)
    (z : Primitive (l*m)) :
    countDensity z = countDensity (primitiveCRT c z).1 * countDensity (primitiveCRT c z).2 := by
  have h : localCount z = localCount (primitiveCRT c z).1 * localCount (primitiveCRT c z).2 :=
    orientedCRT c z
  unfold countDensity
  rw [Fintype.card_congr (primitiveCRT c),Fintype.card_prod,h]
  push_cast
  ring

theorem density_floor (n : ℕ) (hn : 0 < n) (ho : Odd n) [NeZero n] (z : Primitive n) :
    floorDensity n ≤ countDensity z := by
  refine @odd_induction (fun m => ∀ [NeZero m] (x : Primitive m), floorDensity m ≤ countDensity x)
    ?_ ?_ n hn ho _ z
  · intro _ x
    obtain ⟨y,hy,_⟩ := matched_one
    rw [show x = y from Subtype.ext (Subsingleton.elim _ _),hy]
    simp [floorDensity]
  · intro p e m hp hodd he hm _ hc ih _ x
    let : NeZero p := ⟨hp.ne_zero⟩
    let : NeZero m := ⟨hm.ne'⟩
    have hr := (site hp he hodd).range
    have hb : 0 ≤ baseWeight (1/(p:ℝ)) := (factor_est hr.1 hr.2).1
    have hl (y : Primitive (p^e)) : baseWeight (1/(p:ℝ)) ≤ countDensity y := by
      refine le_trans ?_ ((site hp he hodd).low true y)
      apply le_mul_of_one_le_right hb
      split <;> norm_num
    rw [floorDensity_mul hp he hm ((Nat.coprime_pow_left_iff he p m).mp hc),floor_split hc]
    refine (mul_le_mul_of_nonneg_left (ih (primitiveCRT hc x).2) hb).trans ?_
    exact mul_le_mul_of_nonneg_right (hl _) (by unfold countDensity; positivity)

end FareyProfile
#print axioms FareyProfile.density_floor
