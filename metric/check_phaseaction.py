"""Exact finite checks for phaseaction.md. Python 3.9+, standard library."""
from fractions import Fraction as F
from math import comb


def transpose(A):
    return tuple(zip(*A))


def mul(A, B):
    return tuple(tuple(sum(a*b for a, b in zip(row, col))
                       for col in transpose(B)) for row in A)


def tr(A):
    return sum(row[i] for i, row in enumerate(A))


def family():
    # At s=0, F=(iS,-I). The imaginary mixed wedges vanish by symmetry.
    # r parametrizes t so sqrt(4+t*t) is rational.
    for k in range(20, 51):
        r = F(k, 32)
        t = r - 1/r
        assert abs(t) <= 1
        S = ((1+t*t, t, 0), (t, 1, 0), (0, 0, 4))
        assert S == transpose(S)
        d = r + 1/r
        U = (((2+t*t)/d, t/d, 0), (t/d, 2/d, 0), (0, 0, 2))
        assert mul(U, U) == S
        assert tr(S) == 6+t*t
        assert tr(U)**2 == 8+t*t+4*d
        assert tr(mul(S, S))/tr(S) == t*t-2+30/(6+t*t)
    print("Exact square root and two rates at 31 rational shears")


def readout():
    # r*sqrt(3) = 3-epsilon*(a+ib). Divide both Pauli means by sqrt(3).
    # Rational quotient derivatives at epsilon=0.
    for a in range(-5, 6):
        for b in range(-5, 6):
            den, dden = 12, -6*a
            dx = F(-2*a*den - 6*dden, den**2)
            dy = F(-2*b, den)
            assert 12*dx == a and -6*dy == b
    print("Linear readout at the reference ray: 121 complex directions")


def binomial(j):
    if j == 0:
        return F(1)
    return F((-1)**(j-1)*comb(2*j, j), (2*j-1)*4**j)


def harmonic():
    # q^2-(4d+2)q+1 changes sign in (0,1/10).
    q0 = F(1, 10)
    for d in (4, 6):
        assert q0*q0-(4*d+2)*q0+1 < 0
    for m in range(2, 65):
        b = abs(binomial(m))
        assert b >= F(1, 4)**m
        assert abs(binomial(m+1)) == b*F(2*m-1, 2*m+2)
        # Finite initial part of the absolute tail, followed by its
        # geometric bound. Both decrease when 0 < q < q0.
        tail = sum(abs(binomial(m+j)*binomial(j))*q0**(2*j)
                   for j in range(1, 9))
        bound = tail + b*q0**18/(1-q0*q0)
        assert bound <= b*q0*q0/(1-q0*q0) < b/2
    print("Square-root harmonics 2 through 64 have a noncancelling leading term")


def batches():
    # Single-variable check of the independent-product estimator.
    # L_R = 10+2t^2 - 8 sqrt(1+t^2/4).
    # L_H = (9/4)(t^2-2+5/(1+t^2/6) - (6+t^2)/3).
    m = 16
    cr = [-8*binomial(j)/4**j for j in range(m+1)]
    cr[0] += 10
    cr[1] += 2
    ch = [F(45, 4)*F(-1, 6)**j for j in range(m+1)]
    ch[0] -= 9
    ch[1] += F(3, 2)
    for k in range(20, 51):
        r = F(k, 32)
        t = r - 1/r
        x = t*t
        targets = (10+2*x-4*(r+1/r),
                   F(9, 4)*(x-2+30/(6+x)-(6+x)/3))
        for coeff, goal in zip((cr, ch), targets):
            mean, second = F(0), F(0)
            # Horner recursion with a fresh product of two independent
            # unbiased estimates of t, each with variance 1/4.
            for c in reversed(coeff):
                second = c*c + 2*c*x*mean + (x+F(1, 4))**2*second
                mean = c + x*mean
            assert mean == sum(c*x**j for j, c in enumerate(coeff))
            assert abs(mean-goal) <= 12*F(1, 4)**(m+1)
            assert mean**2 <= second < 100
    print("Independent polynomial estimators: 62 exact bias and second-moment checks")


def stationary():
    b = (F(1, 6), F(1, 6), F(4, 6))
    db = tuple(F(1, 3)-x for x in b)
    logb = tuple(dx/x for dx, x in zip(db, b))
    dlogb = tuple(-v-v*v for v in logb)
    H = sum(x*x for x in b)
    dH = 2*sum(x*y for x, y in zip(b, db))
    assert all(2*dx-dH+2*x-H-H == 0 for x, dx in zip(b, db))
    # Roots in units of 1/sqrt(6).
    root = (1, 1, 2)
    assert tuple(F(v*v, 6) for v in root) == b
    R = F(sum(root)**2, 6)
    grad = tuple(F(sum(root), v) for v in root)
    dR = sum(g*v for g, v in zip(grad, db))
    dgrad = tuple(g*(dR/R-v)/2 for g, v in zip(grad, logb))
    residual = tuple(u+v-R for u, v in zip(grad, dgrad))
    assert residual == (-F(1, 6), -F(1, 6), F(1, 12))
    D = b[0]-b[2] + (logb[0]-logb[2])/2
    dD = db[0]-db[2] + (dlogb[0]-dlogb[2])/2
    for rate, deriv, expected in ((R, dR, -F(17, 32)), (H, dH, -F(31, 48))):
        lapse = (deriv/rate+sum(logb))/4
        expansion = 3*lapse+1-sum(logb)
        assert dD + D*(expansion-lapse) == expected
    print("H stationary, R residual (-1/6,-1/6,1/12)")
    print("Lorentzian Ricci differences times lapse squared: -17/32 and -31/48")


def visibility():
    # The deterministic phases may have a common offset. Removing this
    # offset does not change 1 - |mean|^2. For a mixture of fair signs
    # the order-two coefficient must be the variance of the slopes.
    weights = (F(1, 6), F(1, 3), F(1, 2))
    for slopes in ((0, 0, 0), (-F(1, 6), -F(1, 6), F(1, 12))):
        trials = [(w/2, s*x) for w, x in zip(weights, slopes)
                  for s in (-1, 1)]
        pair_coeff = sum(p*q*(x-y)**2/2 for p, x in trials for q, y in trials)
        variance = sum(p*x*x for p, x in zip(weights, slopes))
        assert pair_coeff == variance
        assert bool(variance) == any(slopes)
    print("Sign-symmetric phase averaging: squared visibility loss tests the slopes")


if __name__ == "__main__":
    family()
    readout()
    harmonic()
    batches()
    stationary()
    visibility()
