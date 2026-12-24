"""Exact linearization checks for angular rigidity near the warped family."""
from fractions import Fraction as F
from itertools import product
from random import Random


if not __debug__:
    raise SystemExit("Checks require Python without -O.")

D = range(4)
A = range(2)
X = range(2, 4)
rng = Random(77391)


def jet():
    return F(rng.randrange(-7, 8), rng.randrange(1, 8))


def curvature(metric, inverse, d, d2):
    """Christoffel symbols of the first kind, then fully lowered curvature."""
    G = [[[F(1, 2)*(d[j][k][i]+d[k][j][i]-d[i][j][k])
           for k in D] for j in D] for i in D]
    C = [[[sum(inverse[i][r]*G[r][j][k] for r in D)
           for k in D] for j in D] for i in D]
    def r(i, j, k, l):
        second = d2[j][k][i][l]+d2[i][l][j][k]-d2[i][k][j][l]-d2[j][l][i][k]
        return F(1, 2)*second+sum(G[s][i][l]*C[s][j][k]-G[s][i][k]*C[s][j][l]
                                  for s in D)
    ric = [[sum(inverse[i][k]*r(i, j, k, l)
                for i, k in product(D, repeat=2) if inverse[i][k])
            for l in D] for j in D]
    return ric, r


def data(a, da, d2a):
    g = [[F(0) for _ in D] for _ in D]
    q = [[F(0) for _ in D] for _ in D]
    d = [[[F(0) for _ in D] for _ in D] for _ in D]
    e = [[[[F(0) for _ in D] for _ in D] for _ in D] for _ in D]
    for i in X:
        g[i][i], q[i][i] = a*a, 1/(a*a)
        for m in A:
            d[m][i][i] = 2*a*da[m]
            for n in A:
                e[m][n][i][i] = 2*(a*d2a[m][n]+da[m]*da[n])
    return g, q, d, e


def symmetric(n):
    m = [[jet() for _ in range(n)] for _ in range(n)]
    return [[m[min(i, j)][max(i, j)] for j in range(n)] for i in range(n)]


def linearized():
    # Base normal coordinates, diagonal (-1,1). Base Gaussian curvature K.
    a, phi, K = 1+abs(jet()), jet(), jet()
    dA = (jet(), jet())
    V = [-dA[0], dA[1]]
    hess = ((-phi,0),(0,phi))

    def traceless(p,q):
        return ((p,q),(q,p))

    T = traceless(jet(),jet())
    # Traceless first base derivatives satisfying Codazzi.
    x, y = jet(), jet()
    D1 = [traceless(x,y), traceless(y,x)]
    D1.extend(traceless(jet(),jet()) for _ in X)
    D2 = [[traceless(jet(),jet()) for r in D] for s in D]
    for m,n in product(D,repeat=2):
        if n < m:
            D2[m][n] = D2[n][m]

    def sample(t):
        g,q,d,e = data(a,dA,hess)
        g[0][0] = q[0][0] = -1
        g[1][1] = q[1][1] = 1
        e[1][1][0][0] = 2*K
        for i,j in product(A, repeat=2):
            g[i][j] += t*T[i][j]
            # Formal inverse through first order. Higher powers need not match.
            q[i][j] -= (1 if i==j else -1)*t*T[i][j]
            for m in D:
                d[m][i][j] += t*D1[m][i][j]
                for n in D:
                    e[m][n][i][j] += t*D2[m][n][i][j]
        return curvature(g,q,d,e)[0]

    # Each entry is polynomial of degree at most four with this formal inverse.
    blocks = {t:sample(t) for t in (-2,-1,1,2)}
    def delta(i,j):
        return (blocks[-2][i][j]-8*blocks[-1][i][j]+8*blocks[1][i][j]
                -blocks[2][i][j])/F(12)

    def base(i,j):
        lap = D2[2][2][i][j]+D2[3][3][i][j]
        return (K*T[i][j]+sum(V[m]*D1[m][i][j] for m in A)/a-lap/(2*a*a))

    assert delta(0,0)+delta(1,1) == base(0,0)+base(1,1)
    assert delta(0,1) == base(0,1)
    for i,j in product(A,X):
        assert delta(i,j) == (-D2[0][j][0][i]+D2[1][j][1][i])/2
    tVV = sum(T[i][j]*V[i]*V[j] for i,j in product(A,repeat=2))
    assert delta(2,2) == delta(3,3) == tVV and delta(2,3)==0

    # Adjugate identity at timelike, spacelike and null V.
    for x,y in (V,(F(1),F(1)),(F(1),F(-1)),(F(0),F(0))):
        s = -x*x+y*y
        u,v = T[0][0]*x+T[0][1]*y, T[1][0]*x+T[1][1]*y
        assert (x*u-y*v, x*v-y*u) == (-s*T[0][0],-s*T[0][1])


for _ in range(48):
    linearized()
print("PASS 48 linearized base, mixed and angular Ricci tests")
print("PASS 192 adjugate identities including null and zero gradients")



for a,C,D in product((F(1,3), F(4,3), F(7)), (F(1,4), F(2)), (F(2,3), F(8))):
    lam = -C/a**2-D/a**4
    mu = -a*(C-D/a**2+lam*a**2/3)
    f = C+mu/a-D/a**2+lam*a**2/3
    df = -mu/a**2+2*D/a**3+2*lam*a/3
    d2f = 2*mu/a**3-6*D/a**4+2*lam/3
    assert f == df == 0
    assert -d2f == 2*D/a**4-2*lam > 0

for k in [7,9]:
    # h=A^(1/k), Q5=o(h^(2k-5)), s=o(h^(k-5)).
    assert 2*k-5-k >= (2 if k==7 else 4)
print("PASS 12 double-root identities and both interpolation balances")
