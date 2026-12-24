"""Compute the coupled beam's Ricci and stress tensors with exact rational jets."""
from fractions import Fraction as Q
from itertools import product
from math import exp, sinh


def zero(*shape):
    if not shape:
        return Q(0)
    return [zero(*shape[1:]) for _ in range(shape[0])]


def inverse(a):
    n = len(a)
    r = range(n)
    rows = [[Q(x) for x in a[i]]+[Q(i == j) for j in r] for i in r]
    for j in r:
        k = next(k for k in range(j, n) if rows[k][j])
        rows[j], rows[k] = rows[k], rows[j]
        rows[j] = [x/rows[j][j] for x in rows[j]]
        for i in r:
            if i != j:
                rows[i] = [x-rows[i][j]*y for x, y in zip(rows[i], rows[j])]
    return [row[n:] for row in rows]


def curvature(g, dg, ddg):
    """Input derivative slots first. Riemann order a,b,c,d for R^a_bcd."""
    n = len(g)
    r = range(n)
    gu = inverse(g)
    dgu = zero(n, n, n)
    for p, i, j in product(r, repeat=3):
        dgu[p][i][j] = -sum(gu[i][a]*dg[p][a][b]*gu[b][j] for a, b in product(r, repeat=2))

    def twice_lower(d, i, j, k):
        return d[j][i][k]+d[k][i][j]-d[i][j][k]

    conn = zero(n, n, n)
    dconn = zero(n, n, n, n)
    for i, j, k in product(r, repeat=3):
        conn[i][j][k] = sum(gu[i][a]*twice_lower(dg, a, j, k) for a in r)/2
        for p in r:
            dconn[p][i][j][k] = sum(
                dgu[p][i][a]*twice_lower(dg, a, j, k)
                +gu[i][a]*twice_lower(ddg[p], a, j, k) for a in r)/2
    tensor = zero(n, n, n, n)
    for a, b, c, d in product(r, repeat=4):
        tensor[a][b][c][d] = (dconn[c][a][d][b]-dconn[d][a][c][b]
                              +sum(conn[a][c][j]*conn[j][d][b]
                                   -conn[a][d][j]*conn[j][c][b] for j in r))
    ric = [[sum(tensor[a][b][a][d] for a in r) for d in r] for b in r]
    return ric, tensor


def check_source():
    # Use s=0 where both exponential factors are 1. An arbitrary linear
    # term in psi preserves its Laplacian and tests nonzero first derivatives.
    kap, sig, gam = Q(2, 3), Q(3, 5), Q(7, 5)
    for m, c, t, grad in ((2,Q(3,5),Q(4,5),Q(2,7)), (0,1,0,0), (1,1,0,0)):
        assert c*c+t*t == 1
        g, dg, ddg = zero(4,4), zero(4,4,4), zero(4,4,4,4)
        g[0][0], g[0][1], g[1][0] = 3, -1, -1
        dg[0][0][0], dg[2][0][0], dg[3][0][0] = 5, 1, -3
        for j in (2, 3):
            g[j][j] = 1
            dg[2][j][j] = 2*grad
            ddg[2][2][j][j] = 4*grad**2-4*kap*sig
        lap = -2*kap*m*m*(sig*(9+c*c-t*t)+6*gam)
        for a, b in product((0,2,3), repeat=2):
            ddg[a][b][0][0] = 3*a*b+2
        ddg[3][3][0][0] = lap-ddg[2][2][0][0]
        # Build F_{mu nu} from coefficients along A_1,A_2, whose metric
        # is diag(2,4) in -tr. Contract with the actual inverse metric.
        f = zero(4,4,2)
        f[2][0] = [m*c, m*t]
        f[3][0] = [-m*t, m*c]
        for a in (2, 3):
            f[0][a] = [-v for v in f[a][0]]
        gu = inverse(g)
        ids = range(4)
        def contraction(i, j):
            return sum(gu[a][b]*weight*f[i][a][z]*f[j][b][z]
                       for a, b in product(ids, repeat=2)
                       for z, weight in enumerate((2,4)))
        assert sum(gu[i][j]*contraction(i,j) for i,j in product(ids, repeat=2)) == 0
        q = zero(4,4)
        q[0][0] = m*m*(12-2*c*c-4*t*t)
        q[2][2] = q[3][3] = 2
        ric, r = curvature(g, dg, ddg)
        for i, j in product(ids, repeat=2):
            assert ric[i][j] == kap*(sig*q[i][j]+gam*contraction(i,j))
        assert sum(gu[i][j]*ric[i][j] for i,j in product(ids, repeat=2)) == 4*kap*sig
        # Add two independent harmonic tidal terms. At the center the
        # metric and first derivatives are unchanged. Only this Hessian moves.
        change = [[7,-4],[-4,-7]]
        for a, b in product(range(2), repeat=2):
            ddg[a+2][b+2][0][0] += 2*change[a][b]
        ric2, r2 = curvature(g, dg, ddg)
        assert ric == ric2
        for a, b in product(range(2), repeat=2):
            delta = sum(g[0][j]*(r2[j][a+2][0][b+2]-r[j][a+2][0][b+2]) for j in ids)
            assert delta == -change[a][b]
    print("All 16 Einstein components and both tidal directions agree at 3 exact jets")


def changing_front():
    # Independently allow both u derivatives and off-diagonal front metric.
    g, dg, ddg = zero(4,4), zero(4,4,4), zero(4,4,4,4)
    g[0][0], g[0][1], g[1][0] = 5, -1, -1
    g[2][2], g[2][3], g[3][2], g[3][3] = 3, 1, 1, 2
    for i,j in ((0,0), (2,2), (2,3), (3,3)):
        for a in (0,2,3):
            dg[a][i][j] = dg[a][j][i] = (2+a)*(1+i)+j
            for b in (0,2,3):
                ddg[a][b][i][j] = ddg[a][b][j][i] = (3+a*b)*(i+1)+(a+b)*j
    def screen(a):
        return [row[2:] for row in a[2:]]
    ric, _ = curvature(g, dg, ddg)
    front, _ = curvature(screen(g), [screen(d) for d in dg[2:]],
                         [[screen(d) for d in row[2:]] for row in ddg[2:]])
    assert ric[1] == [0]*4 and screen(ric) == front
    assert front[0][0] != 0
    print("Non-diagonal evolving front: transverse Ricci reduction and parallel null contraction pass")


def quadrature():
    # Check the integral formula away from s=0, including negative limits.
    cap, sig, gam = .43, .71, .59
    def source(s, mode):
        e = sig*exp(-2*cap*sig*s*s)
        return -2*cap*exp(2*s)*(e if mode == 2 else 9*e+6*gam)
    def profile(s, mode):
        n = 400
        def term(j):
            r = s*j/n
            kernel = sinh(2*(s-r))/2 if mode == 2 else s-r
            return kernel*source(r, mode)
        return s/(3*n)*sum((1 if j in (0,n) else 2+2*(j%2))*term(j)
                           for j in range(n+1))
    for s in (-1.2, -.1, .5, 1.1):
        for mode in (0, 2):
            h = .002
            a,b,c,d,e = [profile(s+i*h, mode) for i in range(-2,3)]
            second = (-a+16*b-30*c+16*d-e)/(12*h*h)
            assert abs(second-mode**2*c-source(s,mode)) < 2e-6
    print("Two metric profile equations at four noncentral points: residuals below 2e-6")


if __name__ == "__main__":
    check_source()
    changing_front()
    quadrature()
    print("PASS")
