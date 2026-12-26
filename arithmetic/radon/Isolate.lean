import Kernels

/-! Necessary conditions on an arbitrary linear relation among all 8232 energies. -/
namespace Radon343
open Spatial

theorem lagval (b : Fin 3) (j : Fin 7) :
    (lag b j).val = 7*(b.val+1)+49*j.val := by
  rw [lag, ZMod.val_natCast, Nat.mod_eq_of_lt]
  omega

theorem lag_ne (b : Fin 3) (j : Fin 7) : lag b j ≠ 0 := by
  intro h
  have := lagval b j
  rw [h, ZMod.val_zero] at this
  omega

theorem lag_inj (b c : Fin 3) (j k : Fin 7) :
    lag b j = lag c k ↔ b=c ∧ j=k := by
  constructor
  · intro h
    have hv := congrArg ZMod.val h
    rw [lagval, lagval] at hv
    constructor <;> apply Fin.ext <;> omega
  · rintro ⟨rfl,rfl⟩
    rfl

theorem lag_not_neg (b c : Fin 3) (j k : Fin 7) : lag b j + lag c k ≠ 0 := by
  intro h
  have hv := congrArg ZMod.val h
  rw [ZMod.val_add, lagval, lagval, ZMod.val_zero] at hv
  omega

theorem lag_49 (b : Fin 3) (j : Fin 7) :
    (49 : Z) - lag b j ≠ 0 ∧ (49 : Z) + lag b j ≠ 0 := by
  have hv : (49 : Z).val = 49 := by decide
  constructor
  · intro h
    have he := congrArg ZMod.val (sub_eq_zero.mp h)
    rw [hv,lagval] at he
    omega
  · intro h
    have he := congrArg ZMod.val h
    rw [ZMod.val_add, hv, lagval, ZMod.val_zero] at he
    omega

def mix (c : Key → ℝ) (d : Dir) (l : Fin 7) (t : Z) : ℝ :=
  ∑ b : Fin 3, ∑ j : Fin 7, c (d,l,b,j) * K (lag b j) t

theorem atLag (c : Key → ℝ) (d : Dir) (l : Fin 7) (b : Fin 3) (j : Fin 7) :
    mix c d l (lag b j) = - c (d,l,b,j) := by
  unfold mix
  rw [Fintype.sum_eq_single b]
  · rw [Fintype.sum_eq_single j]
    · simp [K, δ, lag_ne, lag_not_neg]
    · intro k hk
      simp [K, δ, lag_ne, sub_eq_zero, lag_inj, Ne.symm hk, lag_not_neg]
  · intro a ha
    apply Finset.sum_eq_zero
    intro k _
    simp [K, δ, lag_ne, sub_eq_zero, lag_inj, Ne.symm ha, lag_not_neg]

theorem at49 (c : Key → ℝ) (d : Dir) (l : Fin 7) : mix c d l 49 = 0 := by
  unfold mix
  apply Finset.sum_eq_zero
  intro b _
  apply Finset.sum_eq_zero
  intro j _
  simp [K, δ, (lag_49 b j).1, (lag_49 b j).2, show (49 : Z) ≠ 0 by decide]

theorem atZero (c : Key → ℝ) (d : Dir) (l : Fin 7) :
    mix c d l 0 = (∑ b : Fin 3, ∑ j : Fin 7, c (d,l,b,j)) * 2 := by
  simp [mix, K, δ, lag_ne, Finset.sum_mul]

theorem mix_zero {c : Key → ℝ} (h : ∑ i, c i • energy i = 0) :
    ∀ x y : Z, ∑ d, ∑ l, mix c d l (dot d l x y) = 0 := by
  have he : liftK (∑ i, c i • row i) = 0 := by
    rw [map_sum]
    simp only [map_smul, ← expansion, h]
  have ev : ∀ z, (∑ i, c i • row i) (-z) = (∑ i, c i • row i) z := by
    intro z
    simp only [Finset.sum_apply, Pi.smul_apply, row_even]
  intro x y
  have hz := congrFun (recover_even _ ev he) (x,y)
  simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, row, proj,
    Fintype.sum_prod_type, Pi.zero_apply] at hz
  exact hz

private theorem per' {F : Z → ℝ} (step : ∀ t, F t = F (t+49)) (t : Z) (a : ℕ) :
    F (t+49*a) = F t := by
  induction a with
  | zero => simp
  | succ a ih =>
    rw [Nat.cast_succ, mul_add, mul_one, ← add_assoc, ← step, ih]

theorem necessary {c : Key → ℝ} (h : ∑ i, c i • energy i = 0) :
    (∀ d l b j, c (d,l,b,j) = c (d,l,b,0)) ∧
    (∀ d l, ∑ b : Fin 3, c (d,l,b,0) = 0) ∧
    (∀ d b, ∑ l : Fin 7, c (d,l,b,0) = 0) := by
  have hz := mix_zero h
  have per := isolate343 (mix c) hz
  have hn (d l) : mix c d l 0 = 0 := by
    rw [per, zero_add, at49]
  have same (d l b j) : c (d,l,b,j) = c (d,l,b,0) := by
    have e : lag b j = lag b 0 + 49*(j.val : Z) := by simp [lag]
    apply neg_injective
    rw [← atLag, ← atLag, e, per' (per d l)]
  refine ⟨same, ?_, ?_⟩
  · intro d l
    have hr := hn d l
    rw [atZero] at hr
    have hs (b : Fin 3) :
        ∑ j : Fin 7, c (d,l,b,j) = 7 * c (d,l,b,0) := by
      calc
        _ = ∑ _j : Fin 7, c (d,l,b,0) := Finset.sum_congr rfl fun j _ => same d l b j
        _ = _ := by simp
    simp only [hs, ← Finset.mul_sum] at hr
    linarith
  · intro d b
    have h7 := isolate49 (mix c) hz per d
    have hT (k : ℕ) : ∑ l, mix c d l (7*(k : Z)) = 0 := by
      induction k with
      | zero => simp [hn]
      | succ k ih => rw [Nat.cast_succ, mul_add, mul_one, ← h7, ih]
    have hL : ∑ l, mix c d l (lag b 0) = 0 := by
      simpa [lag] using hT (b.val+1)
    simpa only [atLag, Finset.sum_neg_distrib, neg_eq_zero] using hL
end Radon343
