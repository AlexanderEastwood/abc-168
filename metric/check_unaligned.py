"""Unparameterized shape without a marked angular direction."""
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

# Reuse the independent velocity and gyroscope ODE integrator and its checks.
with redirect_stdout(StringIO()):
    source = run_path(str(Path(__file__).with_name("check_selftime.py")))
jets, MOD, div, residue = (source[key] for key in ("jets", "MOD", "div", "residue"))


def cubic(q, lam):
    poly = 4*q**4-4*q**3-q*q-q-(12*q*q-16*q+4)*lam
    return -(q*q-lam)*poly/(4*q**4*(2*q-1)*(3*q-1))


for j in (2, 16, 98):
    q = j+1
    n = 3*j+2
    for p, r in [(3, 4), (3, -4), (1, 2), (-2, 1), (0, 3)]:
        N = p*p+r*r
        lam = F(r*r, N)
        x, y = jets({j: (p, r)}, n)
        Wdot = (p*x[2*j+1]+r*y[2*j+1]) % MOD
        turn = (p*y[2*j+1]-r*x[2*j+1]) % MOD
        assert turn
        # Remove the first radial time correction from the transverse jet.
        relative = div(p*y[2*j+3]-r*x[2*j+3], turn) - div((2*j+1)*(j+3), 24*j)
        assert relative % MOD == div(-(2*j+1)*(j+1), 8*j*(2*j+3))
        # The next odd relative term comes from the radial quadratic
        # perturbation and the transverse cubic term.
        coef = (p*y[n]-r*x[n]+div((2*j+1)*Wdot*turn, j*N)) % MOD
        assert coef == residue(p*r*N*cubic(q, lam))
        assert cubic(q, lam) < 0
print("PASS 15 direct velocity expansions through cubic shape order, up to degree 296")


for j, ell in ((2, 16), (2, 98), (16, 98)):
    q, Q = j+1, ell+1
    for p, r in [(3, -4), (1, 2), (-2, 1)]:
        x, y = jets({j: (p, 0), ell: (7, r)}, ell+q)
        K = ((-F(j*q, Q)+F(ell*Q, q)+F(1, 2*Q))/(j+ell+1)-F(1, 2*Q*Q))
        assert K > F(ell, 2*j+1)
        assert y[ell+q] == residue(p*r*K)
        ratio = div(y[ell+q], y[ell])-div(ell*x[2*j+1], j*x[j])
        assert ratio % MOD == residue(p*(F(ell, 2*j+1)-K))
print("PASS nine delayed-cosine shape coefficients")

# Integer polynomial lower bound expanded in powers of (q-3).
for q in range(3, 51):
    t = q-3
    p = 4*q**4-4*q**3-q*q-q-(12*q*q-16*q+4)
    assert p == 4*t**4+44*t**3+167*t*t+261*t+140
print("PASS positive polynomial check on q=3 through 50")
