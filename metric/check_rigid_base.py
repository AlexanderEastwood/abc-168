"""Exact Ricci jets for the rigidity and null-wave calculations."""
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
    for i, j in product(D, repeat=2):
        assert sum(metric[i][k]*inverse[k][j] for k in D) == int(i == j)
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


def angular():
    g, q, d, e = data(F(2), [jet(), jet()], symmetric(2))
    g[0][0] = q[0][0] = -1
    g[1][1] = q[1][1] = 1
    for m in D:
        p, l = jet(), jet()
        d[m][0][0] = d[m][1][1] = p
        d[m][0][1] = d[m][1][0] = l
    for m in D:
        for n in range(m, 4):
            # Enforce tr(b^-1 b_mn) = tr(U_m U_n) for determinant constancy.
            t = 2*(d[m][0][0]*d[n][0][0]-d[m][0][1]*d[n][0][1])
            p, l = jet(), jet()
            for u, v in ((m,n),(n,m)):
                e[u][v][0][0], e[u][v][1][1] = p, p+t
                e[u][v][0][1] = e[u][v][1][0] = l
    R, _ = curvature(g, q, d, e)
    block = {}
    for i, j in product(X, repeat=2):
        t = 2*(d[i][0][0]*d[j][0][0]-d[i][0][1]*d[j][0][1])
        block[i,j] = R[i][j]+t/4
    assert block[2,3] == block[3,2] == 0 and block[2,2] == block[3,3]


def null(wave):
    a, kappa, sigma, gamma = [abs(jet())+1 for _ in D]
    H, dh, d2h = jet(), [jet() for _ in D], symmetric(4)
    da, d2a = [jet(), jet()], symmetric(2)
    if wave:
        lam = -kappa*sigma/a**2 - kappa*gamma/(2*a**4)
        base = lam-kappa*gamma/(2*a**4)
        da, d2a = [0,0], [[0,0],[0,0]]
        d2h[1][1] = 2*base
        d2h[2][2] = -d2h[3][3]
        for i in X:
            d2h[1][i] = d2h[i][1] = 0
    g, q, d, e = data(a, da, d2a)
    g[0][0], q[1][1] = H, -H
    g[0][1] = g[1][0] = q[0][1] = q[1][0] = -1
    for m in D:
        d[m][0][0] = dh[m]
        for n in D:
            e[m][n][0][0] = d2h[m][n]
    R, r = curvature(g, q, d, e)
    du, dv = da
    Tv = 2*du*dv + H*dv**2 + a*(2*d2a[0][1]+dh[1]*dv+H*d2a[1][1])
    assert R[2][2] == R[3][3] == Tv and R[2][3] == 0
    assert R[1][1] == -2*d2a[1][1]/a
    for i in X:
        assert R[1][i] == 0 and R[0][i] == -F(1, 2)*d2h[i][1]
    assert R[0][1] == -d2h[1][1]/2-(2*d2a[0][1]+dh[1]*dv)/a
    assert R[0][0] == (H*d2h[1][1]/2+(dh[1]*du+(H*dh[1]-dh[0])*dv-2*d2a[0][0])/a
                       -(d2h[2][2]+d2h[3][3])/(2*a**2))
    if wave:
        for i, j in product(D, repeat=2):
            source = base*g[i][j]+kappa*(sigma+gamma/a**2)*int(i == j and i in X)
            assert R[i][j] == source
        for i,j in product(X, repeat=2):
            assert r(0,i,0,j) == -d2h[i][j]/2


if __name__ == "__main__":
    for _ in range(64):
        angular()
        null(False)
        null(True)
    print("PASS 64 determinant-constrained angular Ricci projections")
    print("PASS 64 unrestricted null-chart Ricci tests")
    print("PASS 64 negative-Lambda wave sources and tidal tensors")
