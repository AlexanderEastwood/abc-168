"""Exact checks for curvepair.md. Run without -O."""
from fractions import Fraction as F
from itertools import permutations

if not __debug__:
    raise RuntimeError("Checks require assertions.")

count = 0
for k in range(112,123):
    c = F(k,100)
    z = F(3,2)-c*c
    m = c*(1-z)/z
    Zp = 1/(-(1-z)/(2*c*z)-c/(z*z))
    for V in (0,1,100,10000):
        dxdy = Zp*V/z-m
        slope = V/dxdy
        assert dxdy < 0 and slope <= 0
        assert V == m*slope/(Zp*slope/z-1)
        count += 1
print("Recovered variance from slope, including the pure case:",count)

# N=4. At the pure lowest label the linearized scalar readings
# reduce up to row transformations to exp((p-3)y) and its derivative
# after positive column rescaling. Take y=0, log 2 for the two runs.
labels = [17,99,577,3363,19601]
base = labels[0]
others = labels[1:]

def column(p):
    u = p-3
    return (1, u, 2**u, u*2**u)

def outgoing(i,j):
    # Clear the positive denominator i-base.
    a,b,c = map(column,(base,i,j))
    v = tuple((i-base)*x-(j-base)*y+(j-i)*z
              for x,y,z in zip(c,b,a))
    assert v[:2] == (0,0)
    return v[2:]

def orient(i,j,k):
    a,b = outgoing(i,j)
    c,d = outgoing(i,k)
    return a*d-b*c

for i,j,k in permutations(others,3):
    assert orient(i,j,k)*(j-i)*(k-i)*(k-j) > 0
a,b,c,d = others
assert orient(a,b,c)>0 and orient(a,c,d)>0
assert orient(b,c,a)>0 and orient(b,c,d)>0 and orient(b,d,a)>0
print("All 24 ordered triples in the four-label graph test passed")
