"""Finite algebra checks for global_wave.md. Uses rational arithmetic."""
from fractions import Fraction as F
from itertools import combinations, product

if not __debug__:
    raise SystemExit("Use with assertions enabled.")

# n starts at one. q_n >= 3*5^(n-1), q_n < 6^n, log 6 < 2.
r = F(17,3)
assert 6-1/r >= r > 5
assert 1+2+2+F(8,6) > 6
t = F(1,5)
# sum n(n-1)t^(n-1) = 2t/(1-t)^3
bound = 12*r/(r-1)*F(2,3)*2*t/(1-t)**3
assert bound < 8
print("Upper bound on total excluded length:", bound)
weights = [3,17]
for _ in range(16):
    weights.append(6*weights[-1]-weights[-2])
for i,q in enumerate(weights):
    assert 3*5**i <= q < 6**(i+1)
    assert all(r*p <= q for p in weights[:i])

# Independent values at a point produce columns (1,q,1-q^2).
count = 0
for a,b,c in combinations(weights,3):
    det = (b-a)*(a*a-c*c)-(c-a)*(a*a-b*b)
    assert det == -(b-a)*(c-a)*(c-b) and b-a != 0
    count += 1
print("Three-weight variation tests:", count)

# At rest V=2*r^2 fixes Q_Y. Check the reduced angular acceleration.
count = 0
for r,Q,Qx,Qxx,Qxy in product((F(1,3), F(7,5)), (F(-2),F(0),F(1,2)),
                               (F(0),F(1)), (F(1,4),F(-5)), (F(-1),F(3,2))):
    Qy = r*r - F(3,2) - Q*Q/4
    Qyy = Q-Qxx
    j, b, jx = -Qy, Qx, -Qxy
    Hx = Q*Qx + 2*Qxy + 2*r*(1+Qy)
    Hy = Q*Qy + 2*Qyy - 2*r*Qx
    assert Hx/2 == r*(1-j)-jx+Q*b/2
    assert Hy/2 == -r*b-Qxx+Q*(1-j/2)
    count += 1
print("Twice the reduced acceleration equals the winding field:", count, "jets")
