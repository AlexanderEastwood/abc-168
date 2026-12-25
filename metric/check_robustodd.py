"""Exact sample checks for two-time conservation and sign rounding."""
from fractions import Fraction as F
from itertools import product


# Use rational half angles and integral complex coordinates.
samples = 0
for x, y, b in product(range(-5, 6), range(-5, 6), range(6)):
    # Rotate one energy coordinate so b >= 0 and c = x + i y.
    A = x*x + y*y - b*b
    B = b*x
    err2 = b*b*(x*x+(abs(y)-b)**2)
    # Compare err2 to (|A| + sqrt(2)|B|)^2.
    excess = err2 - A*A - 2*B*B
    assert excess <= 0 or excess**2 <= 8*A*A*B*B
    for j in range(1, 5):
        u, v = F(100-j*j, 100+j*j), F(20*j, 100+j*j)
        C, S = u*u-v*v, 2*u*v
        assert u*u+v*v == C*C+S*S == 1 and C > 0
        assert 2*v*v <= S*S
        D1 = (u*b+v*x)**2+(v*y)**2-b*b
        D2 = (C*b+S*x)**2+(S*y)**2-b*b
        assert (1-C)*A == D2-2*C*D1
        assert S*B == D1-(1-C)*A/2
        samples += 1
print("Two-time reconstruction and sign rounding samples", samples)

# Scale c by sqrt(m-1) to check the mean arc identities over
# nonuniform initial projections onto pointer coordinates.
for m in range(3, 14, 2):
    b = tuple(range(1, m+1))
    tangent = [[(m*(j == i)-1)*b[j] for j in range(m)] for i in range(m)]
    assert all(sum(t[j] for t in tangent) == 0 for j in range(m))
    assert sum(x*x for t in tangent for x in t) == m*(m-1)*sum(x*x for x in b)
    assert min(abs(sum(s)) for s in product((-1, 1),repeat=m)) == 1
print("Mean arc identities and odd sign obstruction for 3 to 13 answers")

# Perfect-readout odd example. Endpoints have equal moduli in every
# energy, whereas the midpoint probabilities shift. With m=9,
# cos(gamma)=1/3, cos(gamma/2)^2=2/3. Use the permutation construction
# of arcparity.md at alpha having cosine 1/4.
for m in (9, 25, 49):
    C = F(1, {9:3, 25:5, 49:7}[m])
    z = (m*C-1)/(m-1)
    assert (1+(m-1)*z)/m == C
    # Midpoint is the normalized sum of the initial and final vectors.
    drift = ((1-C)+(m-1)*abs(z-C))/(m*(1+C))
    assert drift > (1-C)/(7*m)
    print("Outcomes",m,"endpoint drift 0, midpoint L1 drift",drift)

# Coefficient and finite combinatorial checks for the eight-answer bound.
from fractions import Fraction as F
from itertools import product

assert 2*20**2 <= (56-24)**2
assert 24+2*56 == 136
assert 56+136//2 == 124
assert 20**2 <= 7*(132-124)**2
assert 132+56 <= 200
rows8 = [s for s in product([-1,1], repeat=8) if not sum(s)]
assert len(rows8)==70
assert all(sum(a*b for a,b in zip(x,y))%4==0 for x,y in product(rows8,repeat=2))
assert all(t*(t+4)>=0 for t in range(-8,9,4))
assert F(64,7)/96 == F(2,21)
assert F(88*200,96) <= 184
assert F(3,14)-2*F(2,21) == F(1,42)
assert 13*6<28*3
assert 4*(150+2*184)==2072
assert 42*2072<88000
print("Eight-answer rounding, pair capacity, and tail constants verified")
