"""Exact local checks for cosmology.md, standard library Python 3.9+."""
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_characteristics import (settings, gauge, contraction, gram, transpose,
                                   add, mul, dot, lin, e, bracket, norm2)

# The geometry and metric studies have separate check_beam modules.
spec = spec_from_file_location("ricci", Path(__file__).with_name("check_beam.py"))
ricci = module_from_spec(spec)
spec.loader.exec_module(ricci)
zero, curvature, inverse = ricci.zero, ricci.curvature, ricci.inverse


def diagonal(values):
    return [[x*int(i == j) for j in range(5)] for i, x in enumerate(values)]


D = diagonal([3,3,-2,-2,-2])
U = diagonal([-1,1,0,0,0])
J = diagonal([0,0,1,-1,0])
V = gram(settings)
W = gram(gauge)
Wi = inverse(W)


def eigen_test(a, pairs, c=0, sh=0):
    # Use unnormalized generator a. sh = sinh(sqrt(2) p) at a diagonal frame.
    # Pair the output against the gauge basis before raising the output index.
    def df(v):
        return Q(2,3)*sh*int((v[0][0]-v[1][1]).real)

    def dr(v):
        return Q(1,6)*int((v[0][0]+v[1][1]).real)

    dcol = [dot(v, lin((1j,D))) for v in gauge]
    l = add(contraction(a),
            [[c*z*(df(v)*dr(a)-dr(v)*df(a)) for v in settings] for z in dcol])
    g = mul(inverse(V), transpose(l), Wi, l)
    # Check the operator on an entire basis with its diagonal space replaced
    # by orthogonal U, D, J, diag(0,0,1,1,-2) to expose the phase mode.
    axes = [U, D, J, diagonal([0,0,1,1,-2])]
    coords = [list(r) for r in zip(*[[a[i][i] for i in range(4)] for a in axes])]
    assert mul(coords, inverse(coords)) == [[int(i==j) for j in range(4)] for i in range(4)]
    mu = [Q(0)]*36
    if c and sh:
        assert a == U
        mu[1] = Q(8,9)*c*c*sh*sh
    for index, value in pairs:
        mu[4+2*index] = mu[5+2*index] = value
    for j, value in enumerate(mu):
        v = [int(i==j) for i in range(36)]
        if j < 4:
            v[:4] = [r[j] for r in coords]
        assert [sum(x*y for x,y in zip(row,v)) for row in g] == [
            dot(a,a)*value*x for x in v]
    return mu


def speeds():
    assert not any(eigen_test(D, []))
    fine = eigen_test(J, [(1,2), (2,Q(1,2)), (3,Q(1,2))])
    assert [fine.count(v) for v in [0,Q(1,2),2]] == [30,4,2]
    h = lin((1,e(3,4)), (1,e(4,3)))
    b = bracket(J,h)
    assert bracket(b,h) == lin((4,J))
    assert bracket(b,J) == lin((-4,h))
    assert norm2(b) == 8
    print("Unit D: 36 zero eigenvalues. Unit J: 30 zero, 4 half, 2 double.")
    kap, sig, gam, c = Q(1), Q(1,3), Q(1,12), Q(16,5)
    lam2 = 2/(3*kap*sig)
    assert lam2 == 2 and 2*gam*lam2/sig == 1
    for t, sign in [(2,1),(3,1),(4,0),(6,-1)]:
        r = Q(t,2)
        sh = (r**2-r**-2)/2
        mu = eigen_test(U, [(0,2)], c, sh)
        v2 = [1-gam*lam2*x/(sig*t**2) for x in mu]
        assert all(v > 0 for j,v in enumerate(v2) if j != 1)
        assert (v2[1] > 0)-(v2[1] < 0) == sign
        print("t =",t,"central squared speed",v2[1],"Ric_tt",Q(2,3*t*t))


def flrw():
    for t, a2 in [(Q(2), Q(1)), (Q(16), Q(4)), (Q(54), Q(9))]:
        g, dg, ddg = zero(4,4), zero(4,4,4), zero(4,4,4,4)
        g[0][0] = -1
        for i in range(1,4):
            g[i][i] = a2
            dg[0][i][i] = 2*a2/(3*t)
            ddg[0][0][i][i] = -2*a2/(9*t**2)
        ric, _ = curvature(g,dg,ddg)
        expected = zero(4,4)
        expected[0][0] = 2/(3*t**2)
        assert ric == expected
    print("FLRW: all Einstein components at 3 rational jets")


def torus(t, factor, coupling, p, q, w, r):
    # p=phi_t, q=phi_z, w=phi_tz, r=phi_zz. Solve for phi_tt.
    u = r-p/t
    at = coupling*t*(p*p+q*q)/2-1/(4*t)
    az = coupling*t*p*q
    att = coupling*((p*p+q*q)/2+t*(p*u+q*w))+1/(4*t*t)
    atz = coupling*t*(p*w+q*r)
    assert atz == coupling*(p*q+t*(u*q+p*w))
    azz = coupling*t*(w*q+p*r)
    da = [at,az]
    dda = [[att,atz],[atz,azz]]
    g, dg, ddg = zero(4,4), zero(4,4,4), zero(4,4,4,4)
    for i in (0,1):
        b = (2*i-1)*factor
        g[i][i] = b
        for j in (0,1):
            dg[j][i][i] = 2*b*da[j]
            for k in (0,1):
                ddg[j][k][i][i] = 2*b*(dda[j][k]+2*da[j]*da[k])
    for i in (2,3):
        g[i][i] = t
        dg[0][i][i] = 1
    ric, _ = curvature(g,dg,ddg)
    x = [p,q,0,0]
    assert ric == [[coupling*i*j for j in x] for i in x]
    assert 1/t+at >= 3/(4*t)


def focus():
    for p,q in product([0,-2,3], [0,1]):
        torus(*map(Q,[3,5,7,p,q,4,-1]))
    print("Expanding torus: mixed derivative and all Einstein components at 6 jets")
    # kappa=sigma=gamma=C=1. pi/2 < 2, t<2. Energy of local oscillator
    # bounds |u'| by 1. Thus A <= 2/n, exp(-2A) >= 1-4/n.
    n = 32
    lower = (1-Q(4,n))*(1-Q(2,n))**2
    assert lower > Q(1,2)
    print("Focused packet: physical rate squared exceeds", lower, "for n >= 32")


if __name__ == '__main__':
    speeds()
    flrw()
    focus()
    print("PASS")
