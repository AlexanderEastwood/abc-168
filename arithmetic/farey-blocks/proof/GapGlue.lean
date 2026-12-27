import TiltProduct
import ClipTent

/-!
Transport a two-branch change of local density to a global change of the
third-step distance. The common sign is taken only after Chinese
remaindering. No division by the density of a tail endpoint occurs.
-/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

def pairAvg (n : ℕ) [NeZero n] (F : ℝ → ℝ → ℝ) : ℝ :=
  ∑ x : Primitive n, uniformWeight n * F (countDensity x) (countDensity (primitiveNeg x))

variable {l l' N : ℕ} [NeZero l] [NeZero l'] [NeZero N]

private theorem density_crt (c : l.Coprime N) (x : Primitive (l*N)) :
    countDensity x = countDensity (primitiveCRT c x).1 * countDensity (primitiveCRT c x).2 := by
  have eq : localCount x = localCount (primitiveCRT c x).1 * localCount (primitiveCRT c x).2 :=
    orientedCRT c x
  unfold countDensity
  rw [Fintype.card_congr (primitiveCRT c),Fintype.card_prod,eq]
  push_cast
  ring

theorem pairAvg_crt (c : l.Coprime N) (F : ℝ → ℝ → ℝ) :
    pairAvg (l*N) F =
      pairAvg N (fun x y => pairAvg l (fun a b => F (a*x) (b*y))) := by
  unfold pairAvg
  rw [← Equiv.sum_comp (primitiveCRT c).symm, Fintype.sum_prod_type, sum_comm]
  apply sum_congr rfl
  intro x _
  rw [mul_sum]
  apply sum_congr rfl
  intro y _
  simp only [density_crt c, fourNegCRT c, Equiv.apply_symm_apply, statCRT c]
  ring

theorem pairAvg_overlap (hn : 2 < N) :
    pairAvg N (fun x y => min 2 (x+y)) = 2 * (1-distance N 3) := by
  have ha : ∑ z : Primitive N, symmetrize primitiveNeg threeMass z = 1 := by
    have h : (∑ z : Primitive N, threeMass (primitiveNeg z)) = 1 :=
      (Equiv.sum_comp (orient false) threeMass).trans (threeMass_sum N)
    simp only [symmetrize,← sum_div, sum_add_distrib, threeMass_sum, h]
    norm_num
  have hm : 0 ≤ uniformWeight N := by unfold uniformWeight; positivity
  rw [distance_oriented hn, ← Fourth.overlap _ _ ha (stat_sum N), pairAvg, mul_sum]
  apply sum_congr rfl
  intro x _
  rw [mul_min_of_nonneg _ _ hm, mul_add, weight_density, weight_density,
    mul_min_of_nonneg _ _ (by norm_num : (0:ℝ) ≤ 2), min_comm]
  unfold symmetrize threeMass
  congr 1 <;> ring

theorem pairAvg_both (N : ℕ) [NeZero N] (F : ℝ → ℝ → ℝ) :
    pairAvg N (fun x y => F x y + F y x) = 2 * pairAvg N F := by
  have h : pairAvg N (fun x y => F y x) = pairAvg N F := by
    unfold pairAvg
    refine Eq.trans ?_ (Equiv.sum_comp (orient false)
      (fun x => uniformWeight N * F (countDensity x) (countDensity (primitiveNeg x))))
    apply sum_congr rfl
    intro x _
    change _ = uniformWeight N *
      F (countDensity (primitiveNeg x)) (countDensity (primitiveNeg (primitiveNeg x)))
    rw [primitiveNeg_inv x]
  rw [two_mul, ← h]
  simp only [pairAvg,mul_add,sum_add_distrib] at h ⊢
  rw [h]

private theorem clip_shift (x y : ℝ) : min 2 (x+y) = min (2-y) x + y := by
  rw [← min_add_add_right, sub_add_cancel]

private theorem clip_assemble (r b L H M x y : ℝ) (hm : M=(1-r)*L+r*H) :
    min 2 (M*x+b*y) - ((1-r)*min 2 (L*x+b*y)+r*min 2 (H*x+b*y)) =
      clipGap r (L*x) (H*x) (2-b*y) := by
  rw [clip_shift,clip_shift (L*x),clip_shift (H*x),hm,add_mul,mul_assoc (1-r),mul_assoc r H]
  unfold clipGap
  ring

/-- Exact difference of the signed distances from a local identity against
arbitrary tests on both orientations. The remaining modulus may be one. -/
theorem gap_glue {ρ r b L H M : ℝ}
    (c : l.Coprime N) (c' : l'.Coprime N) (hn : 2 < l*N) (hn' : 2 < l'*N)
    (hm : M = (1-r)*L+r*H)
    (h : ∀ F : ℝ → ℝ → ℝ, pairAvg l F - pairAvg l' F =
      ρ * (F M b - ((1-r)*F L b+r*F H b) + (F b M - ((1-r)*F b L+r*F b H)))) :
    distance (l'*N) 3 - distance (l*N) 3 =
      ρ * pairAvg N (fun x y => clipGap r (L*x) (H*x) (2-b*y)) := by
  let A := fun (x y a d : ℝ) => min 2 (a*x+d*y)
  let D := fun x y => clipGap r (L*x) (H*x) (2-b*y)
  have local_gap (x y : ℝ) :
      pairAvg l (A x y) - pairAvg l' (A x y) = ρ * (D x y + D y x) := by
    rw [h]
    dsimp only [A,D]
    rw [clip_assemble r b L H M x y hm,add_comm (b*x) (M*y),add_comm (b*x) (L*y),
      add_comm (b*x) (H*y), clip_assemble r b L H M y x hm]
  have diff : pairAvg (l*N) (fun x y => min 2 (x+y)) -
      pairAvg (l'*N) (fun x y => min 2 (x+y)) =
      ρ * pairAvg N (fun x y => D x y + D y x) := by
    rw [pairAvg_crt c,pairAvg_crt c']
    change pairAvg N (fun x y => pairAvg l (A x y)) -
      pairAvg N (fun x y => pairAvg l' (A x y)) = _
    unfold pairAvg
    rw [← sum_sub_distrib,mul_sum]
    apply sum_congr rfl
    intro x _
    rw [← mul_sub,mul_left_comm ρ]
    exact congrArg (fun z => uniformWeight N * z) (local_gap _ _)
  rw [pairAvg_overlap hn,pairAvg_overlap hn',pairAvg_both] at diff
  change _ = ρ * pairAvg N D
  linarith only [diff]

end FareyProfile
#print axioms FareyProfile.pairAvg_crt
#print axioms FareyProfile.pairAvg_overlap
#print axioms FareyProfile.pairAvg_both
#print axioms FareyProfile.gap_glue
