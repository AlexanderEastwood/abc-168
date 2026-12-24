"""Rational checks for opposite signs and a causal sequence of scalar readings."""
from fractions import Fraction as F
from math import isqrt
from itertools import product

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def cross(a, b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


def combine(s, a, t, b):
    return tuple(s*x+t*y for x,y in zip(a,b))


def sqrt_exact(x):
    r = F(isqrt(x.numerator), isqrt(x.denominator))
    assert r*r == x
    return r


def image(C, v):
    return tuple(dot(row, v) for row in C)


def read(C, l):
    return sum(dot(row, coefs) for row, coefs in zip(C,l))


def mink(a, b):
    return dot(a,b)-2*a[0]*b[0]


e1,e2,z = ((1,0,0),(0,1,0),(0,0,1))
ca,sa = F(8,17),F(15,17)
cb,sb = F(448,1073),F(975,1073)
assert ca**2+sa**2 == cb**2+sb**2 == 1 and ca>cb>0
a1,b1 = e1,e1
a2,b2 = (ca,sa,0),(cb,sb,0)


def at(A):
    P = combine(1,A,-dot(A,a2),a2)
    p2 = dot(P,P)
    assert p2 >= ca**2
    B = combine(cb/p2,P,sqrt_exact(p2-cb**2)/p2,cross(a2,P))
    C = tuple(zip(A,combine(1/sb,B,-cb/sb,A),
                  tuple(x/sb for x in cross(A,B))))
    assert image(C,b1)==A and image(C,b2)==B
    return C


def reflected(C):
    return C[0], C[1], tuple(-x for x in C[2])


path = [at(A) for A in (z,e2,(0,0,-1))]
other = list(map(reflected, path))
for sign, seq in [(1,path),(-1,other)]:
    for C in seq:
        assert dot(C[0],cross(C[1],C[2])) == sign
        assert all(dot(C[i],C[j])==(i==j) for i,j in product(range(3),repeat=2))
        assert dot(a1,image(C,b1)) == dot(a2,image(C,b2)) == 0
    mean = tuple(combine(F(1,2),x,F(1,2),y) for x,y in zip(seq[0],seq[-1]))
    assert mean == tuple((0,0,c) for c in a2)
    for row in product(range(-1,2),repeat=3):
        for i in range(3):
            L = [row if j==i else z for j in range(3)]
            target = read(mean,L)
            u,v = read(seq[0],L),read(seq[-1],L)
            assert u+v==2*target and min(u,v)<=target<=max(u,v)
print("Opposite determinant paths, two centered zeros, common endpoint mean verified")


def test_control(v,w,M2,delta):
    # V=J/sqrt(q), dV/dtau=Z/q^(3/2). Squared norms are rational.
    for i in range(41):
        s = F(i,40)
        f = 3*s*s-2*s*s*s
        d = 6*s*(1-s)/delta
        J = combine(1-f,v,f,w)
        dJ = combine(-d,v,d,w)
        q = -mink(J,J)
        Z = combine(q,dJ,mink(J,dJ),J)
        assert q >= 1 and J[0] > 0 and dot(J,J)/q<=M2
        assert mink(J,Z)==0
        assert 0<=mink(Z,Z)/q**3<=9*M2*(1+M2)**2/delta**2
        if i in (0,40):
            assert q==1 and Z==(0,0,0,0)


def velocity(u):
    t = dot(u,u)
    assert t < 1
    return ((1+t)/(1-t),)+tuple(2*x/(1-t) for x in u)


vectors = [velocity(tuple(F(x,7) for x in p))
           for p in [(0,0,0),(1,2,0),(-3,1,2),(2,0,1),(1,3,-4)]]
M2 = max(dot(v,v) for v in vectors)
for v,w in zip(vectors,vectors[1:]):
    assert mink(v,v)==mink(w,w)==-1
    test_control(v,w,M2,F(1,30))
print("Four timelike velocity transitions, 164 exact speed and acceleration checks")
print("PASS")
