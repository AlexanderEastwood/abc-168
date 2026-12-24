"""Direct Ricci checks in the chart regular at a simple horizon."""
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

spec = spec_from_file_location("jets", Path(__file__).with_name("check_rigid_base.py"))
jets = module_from_spec(spec)
spec.loader.exec_module(jets)


def check(C, D, a, lam, mu):
    f = C+mu/a-D/a**2+lam*a*a/3
    fp = -mu/a**2+2*D/a**3+2*lam*a/3
    fpp = 2*mu/a**3-6*D/a**4+2*lam/3
    g, inv, d, dd = jets.data(a, (F(1), F(0)), ((0, 0), (0, 0)))
    g[0][0], g[0][1], g[1][0], g[1][1] = F(0), F(1), F(1), f
    inv[0][0], inv[0][1], inv[1][0], inv[1][1] = -f, F(1), F(1), F(0)
    d[0][1][1], dd[0][0][1][1] = fp, fpp
    ric, _ = jets.curvature(g, inv, d, dd)
    for i, j in product(range(4), repeat=2):
        assert ric[i][j] == g[i][j]*(lam-D/a**4 if i<2 else lam+C/a**2+D/a**4)
        if i < 2 and j < 2:
            hess = -sum(inv[0][k]*(d[i][j][k]+d[j][i][k]-d[k][i][j])/2
                        for k in range(4))
            assert 2*hess == -fp*g[i][j]
    R = sum(inv[i][j]*ric[j][i] for i,j in product(range(4), repeat=2))
    assert 2*C/(R-4*lam) == a*a
    assert -a*(inv[0][0]+C-D/a**2+lam*a*a/3) == mu
    return f, fp, fpp


count = 0
for C, D, a in product((F(1), F(4, 7)), (F(1, 3), F(3, 5)),
                        (F(1, 3), F(5, 4), F(7, 2))):
    for lam in (F(-1), F(0), F(1, 9)):
        for mu in (F(-2), F(0), F(3)):
            check(C, D, a, lam, mu)
            count += 1
        mu = -a*(C-D/a**2+lam*a*a/3)
        assert check(C, D, a, lam, mu)[0] == 0
        count += 1
    lam = -C/a**2-D/a**4
    mu = -a*(C-D/a**2+lam*a*a/3)
    assert check(C, D, a, lam, mu) == (0, 0, 2*(lam-D/a**4))
    count += 1
print("PASS", count, "regular-chart Ricci, mass and Hessian checks including zeros of f")
