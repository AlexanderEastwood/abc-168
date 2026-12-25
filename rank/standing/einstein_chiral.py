"""Einstein control in the two-sector Fourier and time-jet calculation.

Use the same row conventions, convolution, cofactor, time normalization and
Fourier labels as cubic_witness.py. The Einstein equations and metric differ.
Only the initial slice uses the spatial metric from einstein.md.
"""
from pathlib import Path
import runpy

import sympy as sy

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

shared = runpy.run_path(str(Path(__file__).with_name("cubic_witness.py")))
I, O, K, P, Q, cross, conv, metric = (shared[name] for name in
    ("I", "O", "K", "P", "Q", "cross", "conv", "metric"))
p, q, v = sy.symbols("p q v", real=True)
e, z = sy.symbols("epsilon z", nonzero=True)
waves = [(d, n) for d in range(4) for n in range(-d, d+1, 2)]


def times(a, b):
    return a*b


def row_cross(a, b):
    return sum((a.row(j).cross(b.row(j)) for j in range(3)), sy.zeros(1, 3))


def initial(s):
    # z is the Laurent variable. q and v are the rescaled wave position
    # and velocity on the chosen slice. All unforced integration constants
    # and the initial cubic position and velocity are chosen zero there.
    cosine = (z + 1/z)/2
    w = e*q*cosine
    wt = e*v*cosine
    wz = sy.I*p*z*w.diff(z)
    n = e**2*q*v*(z**2 + z**(-2))/8
    nt_plus_dt = (wt**2 + wz**2)/2 + 3*n

    def exp(a):
        return (1 + a + a**2/2 + a**3/6).expand()

    u, m = exp(w-n), exp(-w-n)
    X = sy.Matrix([[u*(1+wt), -s*sy.I*u*wz, 0],
                   [-s*sy.I*m*wz, m*(1-wt), 0],
                   [0, 0, 1+nt_plus_dt]])
    E = sy.diag(exp(n-w), exp(n+w), 1)

    def split(A):
        result = {}
        for d, h in waves:
            result[d, h, 0] = A.applyfunc(lambda a: a.expand().coeff(e, d).coeff(z, h))
        return result

    X, E = split(X), split(E)
    for h in (-1, 1):
        assert X[1, h, 0] == (q+v)*P/2 + s*h*p*q*Q/2
        assert E[1, h, 0] == -q*P/2
    return X, E


def sector(s):
    X, E = initial(s)
    b, ce, inv, Y, minus_psi = {}, {}, {}, {}, {}
    for j in range(4):
        for d, n in waves:
            u = d, n, j
            b[u] = (conv(X, X, u, cross)/2 + s*n*p*K*X[u]).expand()
            ce[u] = (conv(E, E, u, cross)/2).expand()
            # E[0,0,0] = I. Before inv[u] is inserted, the convolution
            # contains exactly the other terms in the inverse recurrence.
            inv[u] = ((I if u == (0, 0, 0) else O)-conv(E, inv, u, times)).expand()
            minus_psi[u] = conv(inv, b, u, times).expand()
            Y[u] = conv(E, E, u, metric).expand()
            gauss = s*n*p*E[u].row(2) + conv(X, E, u, row_cross, sy.zeros(1, 3))
            assert gauss.expand() == sy.zeros(1, 3), ("Gauss", s, u, gauss.expand())
            assert minus_psi[u] == minus_psi[u].T, ("symmetry", s, u, minus_psi[u])
            assert minus_psi[u].trace().expand() == (3 if u == (0, 0, 0) else 0), (
                "scalar", s, u, minus_psi[u].trace().expand())
        if j == 3:
            break
        for d, n in waves:
            u = d, n, j
            X[d, n, j+1] = (conv(ce, minus_psi, u, times)/(j+1)).expand()
            E[d, n, j+1] = ((s*n*p*K*ce[u] + conv(X, ce, u, cross))/(j+1)).expand()
    return X, E, Y


if __name__ == "__main__":
    xp, ep, plus = sector(1)
    xm, em, minus = sector(-1)
    for left, right in ((xp, xm), (ep, em), (plus, minus)):
        for (d, n, j), a in left.items():
            assert (a.conjugate() - right[d, -n, j]).expand() == O
    for n in (-1, 1):
        assert plus[1, n, 0] == -q*P
    assert len(plus) == len(minus) == 40
    for u in plus:
        assert (plus[u] - minus[u]).expand() == O, ("metric reality", u)
    print("Einstein chiral Gauss, symmetry, trace and metric reality pass in both sectors.")
    print("All 40 amplitude, harmonic and time blocks agree through cubic amplitude and time degree 3.")
