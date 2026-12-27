import Mathlib
/-!
Represent a local density by successive increments indexed by divisibility.
The final increment is different and the test function can be arbitrary.
The mark with index zero occurs at every point.
-/
noncomputable section
namespace FareyProfile
open Finset

def layer (p z e : ℕ) (b c : ℝ) :=
  (∑ j ∈ range e, if p^j ∣ z then b else 0) + if p^e ∣ z then c else 0

def deltaTest (g : ℝ → ℝ) (b c : ℝ) (j : ℕ) := g (j*b+c) - g (j*b)

def layerWeight (r : ℝ) (j : ℕ) := if j=0 then 1 else r^j/(1-r^2)

def layerMean (g : ℝ → ℝ) (r b c : ℝ) (e : ℕ) :=
  g 0 - g b + (∑ j ∈ range e, layerWeight r j * deltaTest g b b j) +
    layerWeight r e * deltaTest g b c e

private theorem layer_prefix (p z e : ℕ) (b : ℝ) (h : p^e ∣ z) :
    (∑ j ∈ range e, if p^j ∣ z then b else 0) = (e:ℝ)*b := by
  have hx (j : ℕ) (hj : j ∈ range e) :
      (if p^j ∣ z then b else 0) = b :=
    ite_eq_left ((pow_dvd_pow p (mem_range.mp hj).le).trans h)
  rw [sum_congr rfl hx,sum_const,card_range,nsmul_eq_mul]

private theorem apply_prefix (g : ℝ → ℝ) (p z e : ℕ) (b : ℝ) :
    g (∑ j ∈ range e, if p^j ∣ z then b else 0) =
      g 0 + ∑ j ∈ range e, if p^j ∣ z then deltaTest g b b j else 0 := by
  induction e with
  | zero => simp
  | succ e ih =>
    rw [sum_range_succ,sum_range_succ,← add_assoc,← ih]
    by_cases he : p^e ∣ z
    · rw [ite_eq_left he,ite_eq_left he,layer_prefix p z e b he,deltaTest]
      ring
    · simp [he]

theorem apply_layer (g : ℝ → ℝ) (p z e : ℕ) (b c : ℝ) :
    g (layer p z e b c) - g b =
      g 0 - g b + (∑ j ∈ range e, if p^j ∣ z then deltaTest g b b j else 0) +
        (if p^e ∣ z then deltaTest g b c e else 0) := by
  have eq := apply_prefix g p z e b
  unfold layer
  by_cases he : p^e ∣ z
  · rw [ite_eq_left he,ite_eq_left he,layer_prefix p z e b he,deltaTest]
    rw [layer_prefix p z e b he] at eq
    linarith only [eq]
  · simp only [ite_eq_right he,add_zero,eq]
    ring

end FareyProfile
#print axioms FareyProfile.apply_layer
