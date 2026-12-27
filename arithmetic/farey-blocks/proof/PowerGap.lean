import LayerPair
import GapCriterion

/-!
Exact third-step distance change when increasing one odd prime exponent.
The tail need not be odd. There is only one quotient by simultaneous sign.
-/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk
variable {p e N : ℕ} [NeZero p] [NeZero N]

omit [NeZero p] in
private theorem level_bound (ho : 2 < p) (he : 0 < e) : 2 < p^e*N :=
  ho.trans_le ((Nat.le_self_pow he.ne' p).trans
    (Nat.le_mul_of_pos_right _ (NeZero.pos N)))

theorem power_gap (hp : p.Prime) (he : 0 < e) (ho : 2 < p) (cop : p.Coprime N) :
    let r := 1/(p:ℝ)
    let b := baseWeight r
    let c := 1-r^2
    let L := ((e:ℝ)+1)*b
    let H := L+c
    distance (p^(e+1)*N) 3 - distance (p^e*N) 3 =
      r^e/c * pairAvg N (fun x y => clipGap r (L*x) (H*x) (2-b*y)) := by
  intro r b c L H
  refine gap_glue (M := (e:ℝ)*b+c) (cop.pow_left e) (cop.pow_left (e+1))
    (level_bound ho he) (level_bound ho (Nat.succ_pos e)) ?_ ?_
  · dsimp only [H,L,c,b,baseWeight]
    ring
  intro F
  rw [pair_layer_avg hp he ho, pair_layer_avg hp (Nat.succ_pos e) ho]
  exact layer_pair_change F r b c he

omit [NeZero p] in
theorem power_bounds (ho : 2 < p) :
    let r := 1/(p:ℝ)
    0 < r ∧ r < 1 ∧ 8/9 ≤ 1-r^2 ∧ 16/27 ≤ baseWeight r := by
  intro r
  have h : (3:ℝ) ≤ p := by exact_mod_cast ho
  have hr : 0 < r := by unfold r; positivity
  have hs : r ≤ 1/3 := one_div_le_one_div_of_le (by norm_num) h
  have hc : 8/9 ≤ 1-r^2 := by nlinarith
  refine ⟨hr,by linarith,hc,?_⟩
  calc
    (16:ℝ)/27 = (8/9)*(2/3) := by norm_num
    _ ≤ baseWeight r := mul_le_mul hc (by linarith) (by norm_num) (by linarith)

theorem power_monotone (hp : p.Prime) (he : 0 < e) (ho : 2 < p) (cop : p.Coprime N) :
    distance (p^e*N) 3 ≤ distance (p^(e+1)*N) 3 := by
  obtain ⟨hr,hr',hc,_⟩ := power_bounds ho
  rw [← sub_nonneg,power_gap hp he ho cop]
  exact mul_nonneg (div_nonneg (pow_nonneg hr.le e) (by linarith))
    (pairGap_nonneg N hr hr' (lt_add_of_pos_right _ (by linarith)))

theorem power_strict_iff (hp : p.Prime) (he : 0 < e) (ho : 2 < p) (cop : p.Coprime N) :
    let r := 1/(p:ℝ)
    let b := baseWeight r
    let L := ((e:ℝ)+1)*b
    let H := L+(1-r^2)
    distance (p^e*N) 3 < distance (p^(e+1)*N) 3 ↔
      ∃ z : Primitive N, L * countDensity z < 2 - b * countDensity (primitiveNeg z) ∧
      2 - b * countDensity (primitiveNeg z) < H * countDensity z := by
  obtain ⟨hr,hr',hc,_⟩ := power_bounds ho
  intro r b L H
  have hρ : 0 < r^e/(1-r^2) := div_pos (pow_pos hr e) (by linarith)
  rw [← sub_pos,power_gap hp he ho cop,mul_pos_iff_of_pos_left hρ]
  exact pairGap_pos_iff N hr hr' (show L < H from lt_add_of_pos_right _ (by linarith))

end FareyProfile
#print axioms FareyProfile.power_gap
#print axioms FareyProfile.power_bounds
#print axioms FareyProfile.power_monotone
#print axioms FareyProfile.power_strict_iff
