"""Exact inequalities and signed launch identities for barrier.md."""
from fractions import Fraction as F
from itertools import product
from math import factorial

if not __debug__:
    raise SystemExit("Checks require assertions.")


def exp_neg(x):
    """Lower and upper bounds on exp(-x) from positive Taylor terms."""
    n = 40
    assert 0 < x < n
    total = sum(x**i/factorial(i) for i in range(n+1))
    tail = (x**(n+1)/factorial(n+1))/(1-x/(n+2))
    return 1/(total+tail), 1/total


r = F(17, 3)
assert 6-1/r >= r
diag = exp_neg(F(1,2))[0] - exp_neg(F(3,2))[1]
large = exp_neg(r/2)[1]/(1-exp_neg(r*(r-1)/2)[1])
assert diag > F(38,100)
assert large < F(6,100)
assert F(38,100)-1/(r-1)-F(6,100) > F(1,10)
print("Pell ratio persists, diagonal > 0.38, larger tail < 0.06, gap > 0.1")

# Derivative identities need no sign restrictions on the amplitudes.
count = 0
for j, m, W, c in product((F(-5,3), F(1,3), F(9,8), F(3,2)),
                          (F(3), F(-1,2), F(0)), (F(-1), F(0), F(2,3)),
                          (F(-1,2), F(1,3), F(0))):
    D = 3-2*j-W**2-2*c**2
    dc = (D+W**2-W*(1-j))/2
    dW = -m+c*(1-j-W)
    dD = -2*m*W-2*W*dW-4*c*dc
    assert dD == -2*c*D
    assert 2*dc+(1-j)*W == D+W**2
    count += 1
print("Signed constraint and monotonicity identities:", count, "algebraic jets")

assert 2-F(1,4) > F(3,2) and 2*2**3-F(2**17,4) < -F(3,2)
q, m = 3, 2
for _ in range(4):
    assert q*q-2*m*m == 1 and q % 2 == 1
    q, m = 3*q+4*m, 2*q+3*m
    # j=-s^3+4^(-q)s^q at 2 and 8
    assert -8+F(1,2**q) < -F(3,2)
    assert -512+2**q > F(3,2)
print("Two-mode example and four later rungs cross both thresholds")
