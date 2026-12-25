"""Exact cubic necessary conditions for the aligned de Sitter standing wave.

Run python -I cubic_witness.py with SymPy 1.14.  No rank code used.
Ordinary Taylor coefficients in amplitude and in determinant-gauge time.
The wave amplitude is multiplied by k**3 (so scale the nth order by k**(3*n)).
The initial-slice spatial normalization puts a=1 and p=k/a=-k*eta.
Both modes use m=3 time coefficients. The first +3 test needs only m=2.
"""
import sympy as sy

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

p, c, r = sy.symbols("p c r")  # c=cos(p+delta), r=sin(p+delta)
I, O = sy.eye(3), sy.zeros(3)
K = sy.Matrix([0, 0, 1]).hat()
P = sy.diag(1, -1, 0)
Q = K * P


def cross(a, b):
    """Polarization of the 3x3 cofactor, with no symmetry assumed."""
    return sy.Matrix.vstack(*[
        a.row(j).cross(b.row(l)) + b.row(j).cross(a.row(l))
        for j, l in ((1, 2), (2, 0), (0, 1))
    ])


def gauss3(a, b):
    return sum(a[i, 0]*b[i, 1] - a[i, 1]*b[i, 0] for i in range(3))


def contract(a, b):
    return (a.T*b).trace()


def metric(a, b):
    return a*b.T


def conv(a, b, u, op, null=O):
    """Terms of amplitude d, harmonic n, ordinary time coefficient j."""
    d, n, j = u
    value = null
    for (da, na, ja), va in a.items():
        vb = b.get((d-da, n-na, j-ja))
        if vb is not None:
            value = value + op(va, vb)
    return value


def free(name, s, d, n):
    """Every entry independent, including vector, tensor and skew parts."""
    return sy.Matrix(3, 3, sy.symbols(f"{name}{s}_{d}_{n}_0:9"))


def jets():
    constraints = {}
    reality = {}
    # Products contributing to +3 or +1 need exactly these lower harmonics.
    waves = [(0, 0), (1, -1), (1, 1), (2, 0), (2, 2), (2, 4), (3, 1), (3, 3)]
    for s in (1, -1):
        X, E = {(0, 0, 0): I}, {(0, 0, 0): I}
        for n in (-1, 1):
            X[1, n, 0] = (r-p*c-p**2*r)*P + s*n*p*(r-p*c)*Q
            E[1, n, 0] = (-r+p*c-p**3*c)*P + s*n*p**3*r*Q
        for d, n in waves[3:]:
            X[d, n, 0] = free("X", s, d, n)
            E[d, n, 0] = free("E", s, d, n)
        b, cb, ce = {}, {}, {}
        for j in range(4):
            for d, n in waves:
                u = (d, n, j)
                b[u] = (conv(X, X, u, cross)/2 + s*n*p*K*X[u]).expand()
            for d, n in waves:
                u = (d, n, j)
                g = conv(E, b, u, metric).expand()
                if d == 1:
                    reality[u] = reality.get(u, O) + s*g
                if d == 3:
                    reality[n, j] = reality.get((n, j), 0) + s*(g[0, 1]+g[1, 0])/2
                if j < 3:
                    cb[u] = (conv(b, b, u, cross)/2).expand()
                    ce[u] = (conv(E, E, u, cross)/2).expand()
                if j == 0 and d == 2:
                    # Save the skew projection until all cofactors are known.
                    constraints[s, n] = (g[1, 0]-g[0, 1])/2
            if j == 3:
                break
            for d, n in waves:
                u = (d, n, j)
                X[d, n, j+1] = ce[u]/(j+1)
                E[d, n, j+1] = ((s*n*p*K*cb[u] + conv(X, cb, u, cross))/(j+1)).expand()
                if j == 0 and d == 1:
                    # All three Gauss components, metric skew and determinant.
                    gauss = s*n*p*E[u].row(2)
                    for i in range(3):
                        gauss += I.row(i).cross(E[u].row(i)) + X[u].row(i).cross(I.row(i))
                    g = conv(E, b, u, metric)
                    det = conv(E, ce, u, contract, 0)-conv(b, cb, u, contract, 0)
                    assert gauss.expand() == sy.zeros(1, 3)
                    assert (g-g.T).expand() == O
                    assert det.expand() == 0
                if j == 0 and d == 2:
                    gauss = s*n*p*E[u][2, 2] + conv(X, E, u, gauss3, 0)
                    skew = constraints[s, n]
                    det = (conv(E, ce, u, contract, 0)-conv(b, cb, u, contract, 0))/3
                    constraints[s, n] = (gauss, skew, det)
    for n in (-1, 1):
        for j in range(4):
            assert reality[1, n, j].expand() == O
    return constraints, reality


def verify():
    spatial, R = jets()

    def combination(n, a, b, d):
        # Gauss and skew difference, determinant sum
        gp, vp, hp = spatial[1, n]
        gm, vm, hm = spatial[-1, n]
        return a*(gp-gm) + b*(vp-vm) + d*(hp+hm)

    cubic3 = R[3, 2]-4*R[3, 1]+(9*p**2+4)*R[3, 0]/2
    cubic3 += combination(
        2, p**2*(-c*p+p**2*r-4*r)/2,
        -p**2*(4*c*p**3+10*c*p+6*p**2*r+3*r),
        p**3*(-2*c*p+2*p**2*r+11*r))
    cubic3 += combination(
        4, p**2*(-2*c*p+2*p**2*r+r)/4,
        p**2*(16*c*p**3-20*c*p+60*p**2*r+3*r)/2,
        p**3*(-16*c*p+4*p**2*r-11*r))
    target3 = -4*p**6*((2*c*p**2-5*p*r)*(c**2+r**2)+3*c*r**2)
    assert (cubic3-target3).expand() == 0
    print("Exact +3k identity verified. At p = pi, delta = 0:", target3.subs({p:sy.pi, c:-1, r:0}))

    # Direct third-time-jet test. Eliminate the 12 spatial rows from
    # a fresh combination of R, without differentiating any constraint.
    # At each mode, pivot on E11, E33, E21 in that order.
    derivative = (6*R[3, 3] - 36*R[3, 2] + (60 + 9*p**2)*R[3, 1]
                  - (16 + 54*p**2)*R[3, 0])/2
    for sign in (1, -1):
        for n in (2, 4):
            gauss, skew, det = spatial[sign, n]
            for row, index in ((det, 0), (gauss, 8), (skew, 3)):
                pivot = sy.Symbol(f"E{sign}_2_{n}_{index}")
                denominator = row.expand().coeff(pivot)
                assert denominator == {0: 1, 8: sign*n*p, 3: sy.Rational(1, 2)}[index]
                factor = sy.cancel(derivative.expand().coeff(pivot)/denominator)
                derivative = (derivative - factor*row).expand()
    expected_derivative = -p*(target3.diff(p) + c*target3.diff(r) - r*target3.diff(c))
    assert (derivative - expected_derivative).expand() == 0
    print("The third-time-jet combination gives -p times the derivative of the +3k source.")

    cubic1 = ((c*p**3+4*c*p+8*r)*R[1, 0]/2 + (-8*c*p+p**2*r+12*r)*R[1, 1]/2
              + (c*p-12*r)*R[1, 2] + 3*r*R[1, 3])
    cubic1 += combination(
        0, p**2*(9*c**2*p**2+14*p**2*r**2-r**2)/2, 0,
        2*p**3*(2*c**2*p**2-8*c*p*r+2*p**2*r**2-15*r**2))
    cubic1 += combination(
        2, -p**2*(c**2*p**2+4*c*p**3*r-10*c*p*r+20*p**2*r**2+r**2)/2,
        2*p**3*(2*c**2*p**3-5*c**2*p-26*c*p**2*r+5*c*r+6*p**3*r**2-45*p*r**2),
        -2*p**3*(5*c**2*p**2+2*c*p**3*r-25*c*p*r+19*p**2*r**2-15*r**2))
    target1 = 8*p**7*(-c**4*p**2+2*c**3*p*r-6*c**2*p**2*r**2-c**2*r**2
                      -10*c*p*r**3+3*p**2*r**4+12*r**4)
    assert (cubic1-target1).expand() == 0
    print("Exact +k identity verified. At p = pi, delta = 0:", target1.subs({p:sy.pi, c:-1, r:0}))

    # d/dp at fixed phase with c=cos(p+delta) and r=sin(p+delta).
    f = (2*p**2+3*r**2)*c-5*p*r
    df = f.diff(p)-r*f.diff(c)+c*f.diff(r)
    expected = -p*c+r*(1-2*p**2-9*r**2)
    assert (df-expected-6*r*(c**2+r**2-1)).expand() == 0
    # At a zero of f, y=p*c/r is positive. The identities below
    # convert f=0 into 9*r**2 = 3*(1-y)*(3-2*y).
    y = p*c/r
    assert sy.cancel((3*c**2-y*(5-2*y))-c*f/r**2) == 0
    assert sy.cancel(9*r**2-3*(1-y)*(3-2*y)
                     -9*(c**2+r**2-1)+3*c*f/r**2) == 0
    assert sy.cancel(expected/r-(1-y-2*p**2-9*r**2)) == 0
    print("Linear spatial constraints and arbitrary-phase simple-zero identities verified.")


if __name__ == "__main__":
    verify()
