import CRT
import Orbit
import Tensor
import TensorJoin

/-! Exact rank reduction, including the odd-odd contribution. -/
namespace CR
open Matrix
open scoped Kronecker
variable {m n : ℕ} [NeZero m] [NeZero n]

theorem rank_balance {h : ZMod n} (hh : h ≠ 0) :
    (kernels h).rank + (center h).rank = (B (0:ZMod n)).rank + (symBank h).rank := by
  have hjoin := rank_join (mean_idem n) (span_zero n) (mean_range h) (span_energy hh)
  rw [mean_sym] at hjoin
  rw [kernel_eq, Matrix.rank_smul_of_mem_nonZeroDivisors _ (by norm_num)]
  exact hjoin

theorem unsigned_split (c : m.Coprime n) (h : ZMod (m*n)) :
    (B h).rank = (B (ZMod.chineseRemainder c h).1).rank * (B (ZMod.chineseRemainder c h).2).rank := by
  rw [← rank_reindex (normEq c) (gridEq c),split_B c,rank_kron]

theorem zero_split (c : m.Coprime n) :
    (B (0:ZMod (m*n))).rank = (B (0:ZMod m)).rank * (B (0:ZMod n)).rank := by
  rw [unsigned_split c,map_zero]
  rfl

theorem center_split (c : m.Coprime n) (h : ZMod (m*n)) :
    (center h).rank = (center (ZMod.chineseRemainder c h).1).rank *
      (center (ZMod.chineseRemainder c h).2).rank := by
  rw [← rank_reindex (normEq c) (gridEq c),split_center c,rank_kron]

theorem sym_eq (h : ZMod n) : symBank h = evenPart (flip n) (B h) := by
  rw [evenPart_eq,flip_B]
  rfl

theorem split_sym (c : m.Coprime n) (h : ZMod (m*n)) :
    Matrix.reindex (normEq c) (gridEq c) (symBank h) =
    evenPart (flip m ⊗ₖ flip n)
      (B (ZMod.chineseRemainder c h).1 ⊗ₖ B (ZMod.chineseRemainder c h).2) := by
  rw [sym_eq, ← split_flip c, ← split_B c h, evenPart_eq, evenPart_eq]
  have he : Matrix.reindex (normEq c) (normEq c) (flip (m*n)) *
      Matrix.reindex (normEq c) (gridEq c) (B h) =
      Matrix.reindex (normEq c) (gridEq c) (flip (m*n) * B h) :=
    Matrix.submatrix_mul_equiv (flip (m*n)) (B h) (normEq c).symm (normEq c).symm (gridEq c).symm
  rw [he]
  rfl


theorem double_signed_split (c : m.Coprime n) (h : ZMod (m*n)) :
    let x := (ZMod.chineseRemainder c h).1
    let y := (ZMod.chineseRemainder c h).2
    2 * ((symBank h).rank : ℝ) =
      (B x).rank * ((B y).rank : ℝ) +
      (2*((symBank x).rank : ℝ) - (B x).rank) * (2*((symBank y).rank : ℝ) - (B y).rank) := by
  intro x y
  rw [← rank_reindex (normEq c) (gridEq c),split_sym c,sym_eq x,sym_eq y]
  exact even_rank_kron (flip_invol m) (perm_B (-1) x) (flip_invol n) (perm_B (-1) y)

theorem sym_le (h : ZMod n) : (symBank h).rank ≤ (B h).rank := by
  rw [sym_eq,evenPart]
  exact Matrix.rank_mul_le_right _ _

theorem signed_split (c : m.Coprime n) (h : ZMod (m*n)) :
    let x := (ZMod.chineseRemainder c h).1
    let y := (ZMod.chineseRemainder c h).2
    (symBank h).rank = (symBank x).rank * (symBank y).rank +
    ((B x).rank - (symBank x).rank) * ((B y).rank - (symBank y).rank) := by
  intro x y
  have he := double_signed_split c h
  apply Nat.cast_injective (R:=ℝ)
  push_cast [Nat.cast_sub (sym_le x),Nat.cast_sub (sym_le y)]
  dsimp [x,y] at *
  linear_combination he / 2
end CR
