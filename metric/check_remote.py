"""Rational Ricci reduction, retarded kernel and orientation signal checks."""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_beam import curvature, inverse, zero


if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def tr(a):
    return a[0][0]+a[1][1]


def mul(*matrices):
    A = matrices[0]
    for B in matrices[1:]:
        A = [[sum(x*y for x,y in zip(u,v)) for v in zip(*B)] for u in A]
    return A


def scale(t, A):
    return [[t*x for x in row] for row in A]


def add(A, B):
    return [[x+y for x,y in zip(u,v)] for u,v in zip(A,B)]


def diag(x,y):
    return [[x,0],[0,y]]


def check_reduction(n):
    # Arbitrary base and fiber jets with non-diagonal h and off-axis derivatives.
    two = range(2)
    c = F(1+n,3)
    da = [F(n+2,5), F(3-2*n,7)]
    dda = [[F(1+n+i*j+i+j,3) for i in two] for j in two]
    h = [[2+n,1],[1,3+n]]
    dh = [[[F(n+1+2*i-j-k,4) for j in two] for k in two] for i in two]
    ddh = [[[[F(2+n+i+j+k*l+k+l,5) for l in two] for k in two]
            for j in two] for i in two]
    g, dg, ddg = zero(4,4), zero(4,4,4), zero(4,4,4,4)
    eta = (-1,1)
    for i,j in product(two, repeat=2):
        g[i+2][j+2] = h[i][j]
        g[i][i] = eta[i]*c
        for a in two:
            dg[a][i+2][j+2] = dh[a][i][j]
            dg[a][i][i] = 2*g[i][i]*da[a]
            for b in two:
                ddg[a][b][i+2][j+2] = ddh[a][b][i][j]
                ddg[a][b][i][i] = 2*g[i][i]*(dda[a][b]+2*da[a]*da[b])
    direct, _ = curvature(g,dg,ddg)
    H = inverse(h)
    predicted = zero(4,4)
    for a,b in product(two, repeat=2):
        Hess = ddh[a][b]
        for p in two:
            connection = ((p==a)*da[b]+(p==b)*da[a]
                          -(a==b)*eta[a]*eta[p]*da[p])
            Hess = add(Hess,scale(-connection,dh[p]))
        rb = (a==b)*eta[a]*(dda[0][0]-dda[1][1])
        predicted[a][b] = rb-tr(mul(H,Hess))/2+tr(mul(H,dh[a],H,dh[b]))/4
    ric = zero(2,2)
    for a in two:
        term = add(scale(-F(1,2),ddh[a][a]),
                   scale(-tr(mul(H,dh[a]))/4,dh[a]))
        term = add(term,scale(F(1,2),mul(dh[a],H,dh[a])))
        ric = add(ric,scale(eta[a]/c,term))
    for i,j in product(two, repeat=2):
        predicted[i+2][j+2] = ric[i][j]
    assert predicted == direct


def kernel():
    # For p(u)=u^n integrate at u=zeta+v. Compare every coefficient of
    # (d_tau^2-d_zeta^2) G to F. Exponents are (tau,zeta).
    def insert(d,k,v):
        d[k] = d.get(k,0)+v

    for n in range(13):
        f,g,w = {},{},{}
        for i in range(0,n+1,2):
            f[i+1,n-i] = F(comb(n,i),i+1)
            g[i+3,n-i] = F(comb(n,i),2*(i+1)*(i+3))
        for (i,j),v in g.items():
            assert i>=3
            insert(w,(i-2,j),i*(i-1)*v)
            if j>=2:
                insert(w,(i,j-2),-j*(j-1)*v)
        assert f == w
    # Example after the pulse at tau=3, zeta=0.
    # The piecewise test profile (u-1)^4(2-u)^4 on [1,2] is C^3.
    def moment(k):
        return sum(F((-1)**j*comb(4,j)*comb(k,l),5+j+l)
                   for j in range(5) for l in range(k+1))
    assert (9*moment(0)-moment(2))/8 == F(37,27720)


def angular():
    # First derivative of U_chi with respect to the metric perturbation,
    # followed by the two Ricci response coefficients.
    for n in range(-9,10):
        q = F(n,4)
        c,s = (1-q*q)/(1+q*q),2*q/(1+q*q)
        R = [[c,-s],[s,c]]
        Pchi = mul(list(zip(*R)),diag(-2,2),R)
        sigma,gamma,r = F(2,3),F(3,7),F(4,9)
        H,eps = F(1,5),F(1,11)
        dInv = scale(-2*r,diag(H+eps,H-eps))
        source = sigma*tr(mul(dInv,Pchi))/2
        c2,s2 = c*c-s*s,2*c*s
        assert source == 4*r*sigma*eps*c2
        dQ = scale(-source/(sigma+2*r*gamma),Pchi)
        assert tr(dQ) == 0
        dRic = add(scale(sigma+2*r*gamma,dQ),scale(-2*r*gamma,dQ))
        normalized = scale((sigma+2*r*gamma)/(4*r*sigma*sigma*eps),dRic)
        assert normalized[0] == [1+c2*c2-s2*s2,-2*c2*s2]


for j in range(5):
    check_reduction(j)
print("Block Ricci tensor agrees with direct differentiation on five exact jets")
kernel()
print("Retarded kernel verified on monomials through degree 12 and a compact pulse")
angular()
print("Two-component response verified at 19 rational rotations")
print("PASS")
