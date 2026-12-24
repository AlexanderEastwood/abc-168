"""Arithmetic checks for the one-component compact torus readout."""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def vectors(D):
    for y in range(isqrt(D*D//2)+1):
        x = isqrt(D*D-y*y)
        if x*x+y*y == D*D:
            yield x,y


def angle(D,x,y):
    assert x >= y >= 0 and x*x+y*y == D*D
    u = F(2*x*x,D*D)-1
    v = F((x+y)**2,D*D)-1
    assert u*u+v*v == 1
    return u,v,u*u-v*v


tested = 0
for D in range(1,1001):
    for n,m in combinations(vectors(D),2):
        u,v,w = angle(D,*n)
        a,b,c = angle(D,*m)
        assert (u-a)*(v-b) < 0
        assert min(abs(u-a),abs(v-b))*D >= 2
        assert abs(w-c)*D >= 4
        tested += 1
print("Exact first-octant pairs through period 1000:",tested)

for k in range(3,1003):
    D = k*k+1
    _,v,w = angle(D,k*k-1,2*k)
    assert v == F(4*k*(k*k-1),D*D)
    assert 4 <= D*(1-w) <= 32
print("Reverse-order examples checked:",1000)
print("PASS")
