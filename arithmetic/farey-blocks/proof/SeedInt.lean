import Mathlib
namespace FareyProfile.Seed

/-- Encodes (a-b) - (c-d) z. The flag requires a single affine segment
on the whole closed interval [2999999/250000,12]. -/
structure Line where
  ok : Bool
  a : ℕ
  b : ℕ
  c : ℕ
  d : ℕ
  deriving Repr

def leaf (n d : ℕ) : Line :=
  if 240*d ≤ 209*n then ⟨decide (29*n*250000 ≤ 3*2999999*d),2192773316*n,0,205528380*d,0⟩
  else if 60*d ≤ 53*n then ⟨decide (209*n*250000 ≤ 20*2999999*d),678088661*n,0,60582480*d,0⟩
  else if 360*d ≤ 319*n then ⟨decide (53*n*250000 ≤ 5*2999999*d),752913425*n,0,67641420*d,0⟩
  else if 36*d ≤ 32*n then ⟨decide (319*n*250000 ≤ 30*2999999*d),2551047840*n,0,236744970*d,0⟩
  else if 144*d ≤ 133*n then ⟨decide (32*n*250000 ≤ 3*2999999*d),283449760*n,0,24157650*d,0⟩
  else if 60*d ≤ 56*n then ⟨decide (133*n*250000 ≤ 12*2999999*d),451099585*n,0,39283950*d,0⟩
  else if 180*d ≤ 176*n then ⟨decide (56*n*250000 ≤ 5*2999999*d),264743569*n,0,22645020*d,0⟩
  else ⟨decide (176*n*250000 ≤ 15*2999999*d),0,18706191*n,0,1512630*d⟩

def join (u : ℕ) (x y : Line) : Line :=
  ⟨x.ok && y.ok,u*x.a+y.a,u*x.b+y.b,u*x.c+y.c,u*x.d+y.d⟩

def evaluate : List ℕ → ℕ → ℕ → Line
  | [], n,d => leaf n d
  | p::l, n,d => join (p*(p-3)) (evaluate l n d) (evaluate l (n*p) (d*(p-1)))

def mainSeed : List ℕ := [23,29,31,37,41,127,263,1319,12239,344371]

def negTest (l : List ℕ) : Bool :=
  let v := evaluate l 1 1
  v.ok && decide (v.a + 12*v.d < v.b + 12*v.c)

end FareyProfile.Seed
