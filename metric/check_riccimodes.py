"""Exact local tests for riccimodes.md."""
from fractions import Fraction as F
from itertools import permutations, product
from math import comb
from random import Random

if not __debug__:
    raise RuntimeError("Run with assertions.")

rng = Random(16829)
J = range(4)
g = [-1,1,1,1]

def value():
    return rng.randint(-8,8)


def sym():
    m = [[value() for i in J] for j in J]
    return [[m[i][j]+m[j][i] for j in J] for i in J]


def vector():
    return [value() for i in J]


def outer(x):
    return [[a*b for b in x] for a in x]


def trace(h):
    return sum(g[i]*h[i][i] for i in J)


def inner(h,k):
    return sum(g[i]*g[j]*h[i][j]*k[i][j] for i,j in product(J,repeat=2))


def form(h,k):
    return inner(h,outer(k))


def twice_einstein(jet):
    # Normal coordinates at the test point. Only the derivatives
    # of psi matter, so omit terms algebraic in h.
    R = [[sum(g[k]*(jet(i,k,k,j)+jet(j,k,i,k)-jet(k,k,i,j)-jet(i,j,k,k))
              for k in J) for j in J] for i in J]
    return [[R[i][j]-(g[i]*F(trace(R),2) if i==j else 0) for j in J] for i in J]


def det(M):
    n = len(M)
    out = 0
    for order in permutations(range(n)):
        sign = (-1)**sum(j<i and order[j]>order[i] for i in range(n)
                         for j in range(n))
        v = sign
        for i in range(n):
            v *= M[i][order[i]]
        out += v
    return out


for trial in range(256):
    k = vector()
    if trial == 0:
        k = [1,1,0,0]  # null case
    h = outer(vector()) if trial < 128 else sym()
    second = [[sum(h[i][b]*g[b]*h[b][j] for b in J) for j in J] for i in J]
    norm = sum(g[i]*k[i]**2 for i in J)
    symbol = (2*form(second,k)-2*trace(h)*form(h,k)
              +(trace(h)**2-inner(h,h))*norm)
    jet = lambda i,j,a,b: k[i]*k[j]*h[a][b]
    assert symbol == inner(h,twice_einstein(jet))
    if trial < 128:
        assert symbol == 0

    # Isolate all derivative terms of psi in d^2(psi v tensor v)
    # at psi=0 with arbitrary gradient and Hessian, varying v.
    v = [1,1,0,0] if trial==0 else vector()
    u,w = vector(),sym()
    dv = [vector() for i in J]
    def dz(i,a,b):
        return dv[i][a]*v[b]+dv[i][b]*v[a]
    def jet(i,j,a,b):
        return w[i][j]*v[a]*v[b]+u[i]*dz(j,a,b)+u[j]*dz(i,a,b)
    assert inner(outer(v),twice_einstein(jet)) == 0

    # Gram determinant and four independent setting functions.
    B = [vector() for i in J]
    gram = [[sum(B[i][a]*B[j][a]*g[a] for a in J)
             for j in J] for i in J]
    assert det(gram) == -det(B)**2
print("Einstein symbol, rank-one variation and coframe tested:",trial+1,"jets")

# Logarithmic diagonal variations dl_i, taking dl5=-sum(dl1..dl4).
a,b,c,d = 2,3,5,7
e = F(1,a*b*c*d)
A = [[1,1,0,0],[a,b,0,0],[-e,-e,c-e,d-e],
     [-2*e*e,-2*e*e,2*(c*c-e*e),2*(d*d-e*e)]]
assert det(A) != 0

# Count initial data with zero or one time derivative.
N = 340
d = 42*(comb(N+6,3)+comb(N+5,3))
M = comb(N+4,4)
assert d == 572393640 and M == 573352626 and d+105 < M
assert sum(comb(i+2,2) for i in range(N+4)) == comb(N+6,3)
print("Jet obstruction:",M,"coefficients vs",d,"unconstrained initial numbers")

# Check the leading exponents of a small version of the binary tails.
for m in range(1,6):
    for degree in range(1,6):
        B = 2**(m+1)
        while B <= degree:
            B = B**(m+1)
        powers = {sum(x*B**(j+1) for j,x in enumerate(v))
                  for v in product(range(degree+1),repeat=m) if sum(v)<=degree}
        assert len(powers) == comb(m+degree,degree)
        assert B**(m+1)>degree*B**m
print("Binary tail exponents distinct for 25 small menu and degree tests")

def chi(s):
    return 10*s**3-15*s**4+6*s**5


def chi1(s):
    return 30*s**2-60*s**3+30*s**4


def chi2(s):
    return 60*s-180*s**2+120*s**3


for t in [0,1]:
    assert chi(t)==t and chi1(t)==chi2(t)==0

for lam,cs,cc in product([F(1),F(1,2),F(2,3)],[F(1,5),F(1,2)],[F(-3,8),F(0),F(1,6)]):
    speed2 = sum((lam*x)**2 for x in (3,3,-2,-2,-2))
    v0 = -2*(3+3)*lam
    cc1 = cs*speed2
    assert cc1==30*cs*lam**2 and cc1 != cc
    # R00=0, R_aa=cc1, R=3cc1. The scalar matter has pressure equal
    # to density, with kappa times that density equal to cc1/2.
    E00 = 3*cc1/2-cc-cs*speed2/2
    Eaa = cc1-3*cc1/2+cc-cs*speed2/2
    assert E00 == -Eaa == cc1-cc
    assert E00*v0*v0 == -144*lam**2*(cc-cc1)
print("Analytic interpolation through two derivatives and 18 shifted products")
