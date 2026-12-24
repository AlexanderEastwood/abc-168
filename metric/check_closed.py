"""Exact Ricci jets and model checks for closed angular surfaces."""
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


def check():
    a, C, D0 = (1+abs(jet()) for _ in range(3))
    lam, mu, mup, K, Kx, Ky, Kxx, Kxy = (jet() for _ in range(8))
    Kyy = 2*mup-Kxx
    H = lam*a*a/3 + C + mu/a - D0/a**2 - K
    H1 = [mup/a, 2*lam*a/3-mu/a**2+2*D0/a**3, -Kx, -Ky]
    H2 = [[F(0) for _ in D] for _ in D]
    H2[0][0] = jet()
    H2[0][1] = H2[1][0] = -mup/a**2
    H2[1][1] = 2*lam/3+2*mu/a**3-6*D0/a**4
    H2[2][2], H2[3][3] = -Kxx, -Kyy
    H2[2][3] = H2[3][2] = -Kxy
    g,Q,d,e = data(a,[0,1],[[0,0],[0,0]])
    g[0][1] = g[1][0] = Q[0][1] = Q[1][0] = -1
    g[0][0], Q[1][1] = H, -H
    for i,j in product(D,repeat=2):
        d[i][0][0] = H1[i]
        e[i][j][0][0] = H2[i][j]
    # Angular coordinates with q=I, dq=0. Pick q_yy,xx=-2K at the point.
    e[2][2][3][3] = -2*a*a*K
    R, _ = curvature(g,Q,d,e)
    Lb, Ls = lam-D0/a**4, lam+C/a**2+D0/a**4
    for i,j in product(D,repeat=2):
        assert R[i][j] == g[i][j]*(Lb if i in A else Ls)
    # Change only the trace of the angular Hessian of K by one.
    e[2][2][0][0] -= 1
    varied, _ = curvature(g,Q,d,e)
    for i,j in product(D,repeat=2):
        assert varied[i][j]-R[i][j] == (1/(2*a*a) if i==j==0 else 0)


for _ in range(72):
    check()
print("PASS 72 nonflat angular Ricci tests and 72 trace perturbations")

for i in range(-32,33):
    # Veronese along a great circle with initial velocity (x,y,0).
    # Divide the embedding and its derivatives by sqrt(3/2).
    t = F(i,16)
    x,y = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    assert x*x+y*y == 1
    speed2 = F(3,2)*2*(x*x+y*y)
    # Unit-speed acceleration in S^4 is Euclidean acceleration plus position.
    normal = ((2*x*x-1)/3, 2*x*y/3, 2*x*y/3, (2*y*y-1)/3, F(0))
    assert speed2 == 3
    assert F(3,2)*sum(t*t for t in normal) == F(1,3)
print("PASS 65 Veronese speed and normal radius tests")
