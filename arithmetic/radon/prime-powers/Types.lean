import Mathlib

/-!
Indices for normalized prime-power energy measurements. The leading digits
of a direction determine its chart. Each finer level reads another digit.
-/
namespace PPR

abbrev Base (p r : ℕ) := Fin (p^(r+1)) ⊕ Fin (p^r)
abbrev Branch (A : Type) (p s : ℕ) := A × Fin (p^(s-1))
abbrev Dir (p r s : ℕ) := Branch (Base p r) p s
abbrev Lag (p s : ℕ) := Branch (Fin ((p-1)/2)) p s
abbrev Key (p r s : ℕ) := Dir p r s × Lag p s
abbrev RingN (p r s : ℕ) := ZMod (p^(r+s))
abbrev Grid (p r s : ℕ) := RingN p r s × RingN p r s

def agree {A : Type} {p s : ℕ} (k : ℕ) (i j : Branch A p s) : Prop :=
  k = 0 ∨ (i.1 = j.1 ∧ i.2.val ≡ j.2.val [MOD p^(k-1)])

instance {A : Type} [DecidableEq A] {p s : ℕ} (k : ℕ) (i j : Branch A p s) :
    Decidable (agree k i j) := by unfold agree; infer_instance

def slope {p r s : ℕ} (d : Dir p r s) : ℕ :=
  (match d.1 with
  | .inl a => a.val
  | .inr a => p*a.val) + p^(r+1)*d.2.val

def dot {p r s : ℕ} (d : Dir p r s) (z : Grid p r s) : RingN p r s :=
  match d.1 with
  | .inl _ => z.1 + slope d * z.2
  | .inr _ => z.2 + slope d * z.1

def shift {p s : ℕ} (r : ℕ) (b : Lag p s) : ℕ :=
  p^r * (b.1.val+1+p*b.2.val)

def hit {n : ℕ} (a x : ZMod n) : ℝ := if x = a then 1 else 0
def kern {n : ℕ} (h x : ZMod n) : ℝ := 2 * hit 0 x - hit h x - hit (-h) x

def row {p r s : ℕ} (i : Key p r s) (z : Grid p r s) : ℝ :=
  kern (shift r i.2) (dot i.1 z)

def rows (p r s : ℕ) [NeZero p] : Matrix (Key p r s) (Grid p r s) ℝ :=
  Matrix.of row

def directions (p n : ℕ) := (p+1)*p^(n-1)
def lags (p k : ℕ) := if k = 0 then 1 else (p-1)/2*p^(k-1)
def target (p r s : ℕ) :=
  directions p (r+s) + ∑ k ∈ Finset.Icc 1 s, directions p (r+k) * (lags p k - lags p (k-1))

end PPR
namespace PPR

def level {p s : ℕ} (r e : ℕ) (a b : Lag p s) : ℝ :=
  if e = 0 then 0 else (p:ℝ)^(r+e)*(4+2*(if agree e a b then 1 else 0))

end PPR
