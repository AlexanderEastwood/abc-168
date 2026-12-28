import BlockKernel

/-! A variable pair in the three-step Farey comparison.
The profile H uses the joint sign quotient, and every block factor is
folded once. A reversal concerns the actual total variation distances. -/
noncomputable section
namespace FareyProfile.Vary
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

structure Pair where
  p : ℕ
  q : ℕ
  hp : p.Prime
  hq : q.Prime
  hp5 : 5 ≤ p
  hpq : p < q

variable (a : Pair)

def score (T : ℕ) := 2 / floorDensity (3*a.p^6*a.q^6*T)
def gap (T : ℕ) := walk3 (3*a.p^7*a.q^6*T) - walk3 (3*a.p^6*a.q^7*T)

def InBand (T : ℕ) : Prop :=
  0 < T ∧ Odd T ∧ Squarefree T ∧ (∀ r ∈ T.primeFactors, a.q < r) ∧
    19/2 < score a T ∧ score a T < 12

def Allowed (R S B : ℕ) : Prop :=
  InBand a S ∧ InBand a (R*S) ∧ R.Coprime S ∧ (∀ r ∈ S.primeFactors, B < r)

def Reverses (R B : ℕ) : Prop :=
  ∃ S, Allowed a R S B ∧ 0 < gap a S ∧ gap a (R*S) < 0

def core (z x y : ℝ) := wideArm a.p a.q z x y - wideArm a.q a.p z x y

def block (R : ℕ) [NeZero R] (z x y : ℝ) :=
  signAvg R (fun u v => core a z (u*x) (v*y))

def H (R : ℕ) [NeZero R] (z : ℝ) : ℝ := block a R z 1 1

theorem H_one (z : ℝ) :
    H a 1 z = swapArm a.p a.q z 1 - swapArm a.q a.p z 1 := by
  rw [H,block,sign_one]
  simp only [core,mul_one,arm_diag]

theorem block_crt_eq {R S : ℕ} [NeZero R] [NeZero S] (hc : R.Coprime S) (z : ℝ) :
    signAvg (R*S) (core a z) = signAvg S (block a R z) := by
  unfold block signAvg
  rw [block_floor hc,pairAvg_crt hc]
  simp only [div_mul_div_comm]

theorem block_unmarked {R : ℕ} [NeZero R] (ho : Odd R) {z : ℝ} (hz : z ≤ 12) :
    noMarks (block a R z) := by
  have hu : noMarks (core a z) := by
    have h5 := a.hp5
    have hpq := a.hpq
    intro x y h
    rw [core,arm_zero (p:=a.p) (q:=a.q) (by omega) (by omega) hz x y h,
      arm_zero (p:=a.q) (q:=a.p) (by omega) h5 hz x y h,sub_zero]
  have low (u : Primitive R) : 1 ≤ countDensity u / floorDensity R :=
    (one_le_div (floor_bounds R).1).mpr (density_floor R (NeZero.pos R) ho u)
  intro x y h
  unfold block signAvg pairAvg
  apply sum_eq_zero
  intro u _
  exact mul_eq_zero_of_right _ (hu.scale (low u) (low (primitiveNeg u)) x y h)

private theorem inner_scale (p z x y : ℝ) {t : ℝ} (ht : 0 < t) :
    innerTent p z (x*t) (y*t) = t * innerTent p (z/t) x y := by
  unfold innerTent wideTent
  conv_lhs => rw [show z = t*(z/t) by field_simp]
  rw [mul_max_of_nonneg _ _ ht.le,mul_zero,mul_min_of_nonneg _ _ ht.le]
  congr 2 <;> ring

private theorem arm_scale (p q : ℕ) (z x y : ℝ) {t : ℝ} (ht : 0 < t) :
    wideArm p q z (x*t) (y*t) = t * wideArm p q (z/t) x y := by
  unfold wideArm
  rw [← mul_assoc (flatRatio q) x t,← mul_assoc (flatRatio q) y t,
    inner_scale _ _ _ _ ht,inner_scale _ _ _ _ ht]
  ring

theorem diagonal (R : ℕ) [NeZero R] (z : ℝ) {t : ℝ} (ht : 1 ≤ t) :
    block a R z t t = t * H a R (z/t) := by
  have ht' : 0 < t := zero_lt_one.trans_le ht
  rw [block,H,block,sign_smul]
  simp only [mul_one,core,arm_scale _ _ _ _ _ ht',mul_sub]

theorem H_cons {r R : ℕ} [NeZero r] [NeZero R] (ho : Odd R) (hr : r.Prime)
    (h5 : 5 ≤ r) (hc : r.Coprime R) {z : ℝ} (hz : z ≤ 12) :
    H a (r*R) z = unitMass r * H a R z + flatMass r * flatRatio r * H a R (z/flatRatio r) := by
  have h : H a (r*R) z = signAvg (R*r) (core a z) := by
    simp only [mul_comm r]
    simp [H,block]
  rw [h,block_crt_eq a hc.symm]
  have hw := (sparse_weights h5).2.2
  have hfold := sign_sparse (n:=1) hr h5 (by decide : 0 < 1) (by decide) (Nat.coprime_one_right _)
    (block a R z) (block_unmarked a ho hz)
  rw [sign_one] at hfold
  simp only [mul_one,pow_one] at hfold
  rw [hfold,diagonal a R z hw,mul_assoc]
  rfl

end FareyProfile.Vary
#print axioms FareyProfile.Vary.H_one
#print axioms FareyProfile.Vary.H_cons
