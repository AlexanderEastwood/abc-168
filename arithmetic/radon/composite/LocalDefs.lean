import Orbit
/-! Two depths of agreement on primitive pairs. -/
noncomputable section
namespace CR
open Matrix Finset
variable {p : ℕ}

def closeAt (p k j : ℕ) {N : ℕ} (v w : Normal N) : Prop :=
  p^k ∣ (det v.val w.val).val ∧ p^j ∣ (v.val.1-w.val.1).val ∧
    p^j ∣ (v.val.2-w.val.2).val

instance (p k j : ℕ) {N : ℕ} (v w : Normal N) : Decidable (closeAt p k j v w) :=
  by unfold closeAt; infer_instance

def size (p n k j : ℕ) : ℝ :=
  if k=0 then ((p:ℝ)^2-1)*(p:ℝ)^(2*n-2)
  else (if j=0 then (Nat.totient (p^n):ℝ) else (p:ℝ)^(n-j)) * (p:ℝ)^(n-k)

def avg (p n k j : ℕ) : Operator (p^n) := Matrix.of fun v w =>
  if closeAt p k j v w then (size p n k j)⁻¹ else 0

def E (p n k : ℕ) := avg p n k 0
def P (p n r k : ℕ) := avg p n k (k-(r+1))
def Q (p n r k : ℕ) := avg p n k (k-r)

theorem sz_pos (hp : 1 < p) (n k j : ℕ) : 0 < size p n k j := by
  have h : (1:ℝ) < p := by exact_mod_cast hp
  have h₁ : 0 < Nat.totient (p^n) := Nat.totient_pos.mpr (by positivity)
  have h₂ : (0:ℝ) < (p:ℝ)^2-1 := by nlinarith
  unfold size
  split_ifs <;> positivity
end CR
