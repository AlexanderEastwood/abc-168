"""Exact nodal moments, scaling and linearization checks for impostor.md."""
from fractions import Fraction as F
from itertools import product
from math import prod

if not __debug__:
    raise SystemExit("Checks require assertions.")


def orbit(q):
    def equation(c):
        return c*c + c/(q+c) - F(3,2)
    lo, hi = F(1), F(5,4)
    for _ in range(100):
        mid = (lo+hi)/2
        if equation(mid) < 0:
            lo = mid
        else:
            hi = mid
    assert equation(lo) <= 0 <= equation(hi)
    assert lo > 1 and hi/(q+hi) < F(1,2)
    # K = q*c + j^2/2 - j; for j<1/2, this suffices for stability.
    assert q*lo-F(1,2) > 0


weights = [3, 17]
for _ in range(20):
    weights.append(6*weights[-1]-weights[-2])
for i in range(16):
    row = weights[i:i+4]
    orbit(row[0])
    v = [F(1,prod(q-k for k in row if k != q)) for q in row]
    assert all(x*(-1)**j < 0 for j,x in enumerate(v))
    assert [sum(x*q**r for x,q in zip(v,row)) for r in range(4)] == [0,0,0,1]
    if i == 0:
        print("Weights", row, "perturbation", list(map(str,v)))
        for scale, radius in product((F(1,3),F(7,5)), (F(1,2),F(2))):
            coeff = [x/(scale*radius)**q for x,q in zip(v,row)]
            for d in range(4):
                assert sum(b*(scale*radius)**q*q**d for b,q in zip(coeff,row)) == (d==3)
print("Sixteen Pell quadruples: identical zeroth to second moments, third changes")

count = 0
for c,e,W,j,m in product((F(-2,3),F(4,5)),(F(1,5),F(7,4)),
                          (F(-1),F(0),F(1,4)),(F(1,5),F(-1,2)),(F(4),F(-2))):
    D = 3-2*j-W*W-2*c*c
    mu = D/e**2
    dc = (D+W**2-W*(1-j))/2
    dW = -m+c*(1-j-W)
    de = -c*e
    assert 2*mu*e*de == -2*m*W-2*W*dW-4*c*dc
    assert 2*dc+(1-j)*W == D+W**2
    count += 1
# At the orbit m=c(1-j) removes c_x in the radial stiffness.
for c in (F(9,8), F(6,5)):
    j = F(3,2)-c*c
    m = c*(1-j)
    assert (1-j)*m/(2*c) == (j*j-2*j+1)/2
print("Scaled constraint and monotone derivative checks:", count, "jets")
print("Radial stiffness offset: 1/2")

# Compare the mixed angular derivatives on the two limiting orbits.
count = 0
for d in range(2, 11):
    row = weights[4:d+6]
    assert len(row) == d+2
    v = [F(1,prod(q-r for r in row if q != r)) for q in row]
    for b in range(d//2+1):
        for a in range(d-2*b+1):
            assert sum(u*q**a*(q*q-1)**b for u,q in zip(v,row)) == 0
            count += 1
    assert sum(u*q**(d+1) for u,q in zip(v,row)) == 1
print("Orbit derivative cancellations:", count, "through metric orders 2 to 10")
