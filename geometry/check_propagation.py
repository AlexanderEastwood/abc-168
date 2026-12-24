"""Exact checks for propagation.md. Python 3.9+, no external packages."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_geometry import BLOCK
from check_local import FLAG, rows_for, curvature, determinant


def unpack(x):
    # Integer anti-Hermitian matrix from the 12 coordinates.
    m = [[0]*5 for _ in range(5)]
    for i, a in enumerate(x[:4]+[-sum(x[:4])]):
        m[i][i] = 1j*a
    for k, (i, j) in enumerate(BLOCK):
        m[i][j] = x[4+2*k]+1j*x[5+2*k]
        m[j][i] = -m[i][j].conjugate()
    return m


def norm_sq(a):
    t = sum(z.real**2+z.imag**2 for row in a for z in row)
    assert t == int(t) and t < 2**50
    return int(t)


def bracket(a, b):
    return [[sum(a[i][k]*b[k][j]-b[i][k]*a[k][j] for k in range(5))
             for j in range(5)] for i in range(5)]


def triple():
    t = [r for v in FLAG for r in rows_for(v, 1)]
    assert determinant(t) == 2276133803016192
    m = [[curvature(v, w, 1) for w in FLAG] for v in FLAG]
    magnetic = norm_sq(bracket(unpack(m[0][1]), unpack(m[0][2])))
    assert magnetic > 0
    print("Noncommuting magnetic triple, squared commutator norm", magnetic)
    # lambda = 1 and Z = X_1. Then T(Z) = -L.
    l = m[0]
    assert [sum(x*y for x, y in zip(row, FLAG[0])) for row in t] == [
        -x for slot in l for x in slot]
    for a in range(12):
        # One component at a time. A vanishes at 0, so its commutator
        # has zero first derivative. d_i A_j(0)=M_ij/2.
        for i, j in product(range(3), repeat=2):
            assert Q(m[i][j][a]-m[j][i][a], 2) == m[i][j][a]
        # d_k F_ij(0) from the |x|^2 L/4 term.
        def g(k, i, j):
            return Q((k == i)*l[j][a]-(k == j)*l[i][a], 2)
        for j in range(3):
            assert sum(g(i, i, j) for i in range(3)) == l[j][a]
        electric = [[sum(x*y for x, y in zip(t[12*i+a], FLAG[j]))
                     for i in range(3)] for j in range(3)]
        # T_i(X_j)=F_ij while d_j E_i=B(X_j,X_i).
        assert all(-electric[j][i] == m[j][i][a]
                   for i, j in product(range(3), repeat=2))
        assert sum(electric[j][j] for j in range(3)) == 0
    cubic = 2*sum(norm_sq(unpack(x)) for x in l)
    print("Cubic coefficient of detector minus vacuum intensity", cubic)


def hessian():
    # Generate all cyclic right sides from elementary U_{i;jk}.
    # These span the Bianchi space (also checked by the inverse formula).
    ids = range(3)
    triples = list(product(ids, repeat=3))
    for a, b, c in triples:
        if b > c:
            continue
        def slot(i, j, k):
            return int(i == a and sorted((j, k)) == [b, c])
        def rhs(k, i, j):
            return slot(i, j, k)-slot(j, i, k)
        for i, j, k in triples:
            assert rhs(k, i, j)+rhs(i, j, k)+rhs(j, k, i) == 0
        u = {(i, j, k): Q(rhs(j, i, k)+rhs(k, i, j), 3)
             for i, j, k in triples}
        desired = [1, -3, 2]
        for i in ids:
            u[i, i, i] += desired[i]-sum(u[i, j, j] for j in ids)
            assert sum(u[i, j, j] for j in ids) == desired[i]
        for i, j, k in triples:
            assert u[i, j, k] == u[i, k, j]
            assert u[i, j, k]-u[j, i, k] == rhs(k, i, j)
    print("Spatial Hessian formulas checked on 18 symmetric basis inputs per color")


def deriv(f, a):
    return {tuple(n-(s == a) for s, n in enumerate(k)): v*k[a]
            for k, v in f.items() if k[a]}


def add(*fs):
    out = {}
    for f in fs:
        for k, v in f.items():
            out[k] = out.get(k, 0)+v
    return {k: v for k, v in out.items() if v}


def mul(f, g):
    out = {}
    for u, a in f.items():
        for v, b in g.items():
            k = tuple(i+j for i, j in zip(u, v))
            out[k] = out.get(k, 0)+a*b
    return out


def neg(f):
    return {k: -v for k, v in f.items()}


def value(f):
    return f.get((0, 0, 0), 0)


def scalar(lam):
    # Exact polynomial test of a separate two-scalar model in (t,x,y).
    u = {(0,1,0): 1, (1,1,0): lam}
    v = {(0,0,1): 1, (1,0,1): lam, (0,0,2): Q(1,2), (2,0,0): Q(1,2),
         (1,2,0): lam/2, (3,0,0): lam/6}
    def box(f):
        return add(neg(deriv(deriv(f, 0), 0)), deriv(deriv(f, 1), 1),
                   deriv(deriv(f, 2), 2))
    assert box(u) == box(v) == {}
    def field(i, j):
        return add(mul(deriv(u, i), deriv(v, j)), neg(mul(deriv(u, j), deriv(v, i))))
    def electric(i):
        return field(0, i)
    gauss = add(deriv(electric(1), 1), deriv(electric(2), 2))
    assert all(k[0] for k in gauss)  # vanishes everywhere on t=0
    for i in (1, 2):
        assert value(electric(i)) == 0
        for j in (1, 2):
            assert value(deriv(electric(i), j)) == lam*value(field(j, i))
        slope = sum(value(deriv(field(j, i), j)) for j in (1, 2))
        assert slope == value(deriv(electric(i), 0)) == -int(i == 1)
        # Maxwell's acceleration equals the spatial Laplacian of the
        # initial electric field, so the difference is minus its box.
        assert -value(box(electric(i))) == 2*lam*slope


if __name__ == "__main__":
    triple()
    hessian()
    for strength in (Q(-3), Q(0), Q(1), Q(5,7)):
        scalar(strength)
    print("Independent polynomial wave and Maxwell acceleration checks at 4 strengths")
    print("PASS")
