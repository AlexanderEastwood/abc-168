import Mathlib

namespace CR
variable {n : ℕ} [NeZero n]
abbrev Grid (n : ℕ) := ZMod n × ZMod n
def dot (v z : Grid n) := v.1*z.1+v.2*z.2
def det (v w : Grid n) := v.1*w.2-v.2*w.1
def Primitive (v : Grid n) := IsCoprime v.1 v.2
def hit (h t : ZMod n) : ℝ := if t = h then 1 else 0
def K (h : ZMod n) (w z : Grid n) : ℝ :=
  2*hit 0 (dot w z)-hit h (dot w z)-hit (-h) (dot w z)
def Z (w z : Grid n) : ℝ := hit 0 (dot w z)
end CR
