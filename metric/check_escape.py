"""Rational checks for escape.md. No numerical geodesic integration."""
from fractions import Fraction as F
from itertools import permutations, product

ZERO = F(0)
ONE = F(1)
E = tuple(tuple(F(i == j) for j in range(4)) for i in range(4))


def det(matrix):
    total = ZERO
    for p in permutations(range(4)):
        sign = (-1) ** sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))
        term = F(sign)
        for i in range(4):
            term *= matrix[i][p[i]]
        total += term
    return total


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def metric(a, s, h, Q, QL, QY):
    """a=alpha^2, coordinates (Omega=alpha X, L=log s, h, Y).
    Compute alpha^2 g by pulling back the s,t formula in pell.md.
    """
    t = h / s
    Cbar = Q / s  # alpha C
    Cbar_s = (QL - Q) / s**2
    Cbar_Y = QY / s

    def norm(w):
        dO, dL, dh, dY = w
        ds = s * dL
        dt = (dh - t * ds) / s
        eta, zeta = ds - s * dO, dt + t * dO
        cross = -Cbar_Y * dO + a * (Cbar + s * Cbar_s) * dY
        return (-2 * a * eta * zeta + (Cbar**2 - a * t**2) * eta**2 / 2
                + 2 * eta * cross + dO**2 + a * dY**2)

    return tuple(tuple((norm(add(v, w)) - norm(v) - norm(w)) / 2
                       for w in E) for v in E)


def check_jet(a, s, h, Q, QL, QY, QLY, QYY):
    m = metric(a, s, h, Q, QL, QY)
    V = 1 + 2*a + Q**2/2 + 2*QY
    G = V - a*(h - 2)**2/2
    assert m[0] == (G, 1 + QY - G, a, -a*QL)
    assert det(m) == -a**3

    def square(dh, dQ, dQY):
        return metric(a, s, h + dh, Q + dQ, QL, QY + dQY)[0][0]

    # Exact directional derivatives. The square is quadratic in h,Q,QY.
    def deriv(p, q, t):
        return (square(p, q, t) - square(-p, -q, -t))/2

    dG = (ZERO, deriv(ZERO, QL, QLY), deriv(ONE, ZERO, ZERO),
          deriv(ZERO, QY, QYY))
    assert dG == (ZERO, Q*QL + 2*QLY, -a*(h - 2), Q*QY + 2*QYY)
    return m[0], dG


def polynomial(q, a, y):
    # y = r/alpha. Multiply the null equation by q+y.
    return q - y + 2*a*(1 - y*y)*(q + y)


def witness(q, y):
    # Solve backward for a rational a, then use the negative-slope node.
    a = (q - y)/(2*(y*y - 1)*(q + y))
    assert a*q*q > 1 and polynomial(q, a, y) == 0
    QY = -y/(q + y)
    flat, gradient = check_jet(a, F(3, 2), 2 + 2*y, ZERO, ZERO, QY,
                               q*QY, ZERO)
    assert flat[0] == 0
    assert gradient == tuple(-2*y*v for v in flat)
    # Omega(tau) = log(1-y*tau)/y for initial Omega velocity -1.
    for fraction in (ZERO, F(1, 2), F(99, 100)):
        tau = fraction/y
        speed = -1/(1 - y*tau)
        accel = -y/(1 - y*tau)**2
        assert accel + y*speed**2 == 0
        assert (1/y - tau)**2 * speed**2/(2*a) == 1/(2*a*y*y)


def bracket(q, a):
    assert a*q*q > 1
    low, high = ONE, F(q)
    assert polynomial(q, a, low) > 0 > polynomial(q, a, high)
    for _ in range(100):
        mid = (low + high)/2
        if polynomial(q, a, mid) > 0:
            low = mid
        else:
            high = mid
    assert polynomial(q, a, low) > 0 >= polynomial(q, a, high)
    assert high - low == F(q - 1, 2**100)
    assert a*high**2 < a + F(1, 2)
    return low, high


def check_launch():
    """Use alpha=3/2 and a rational nodal jet to compare time derivatives."""
    alpha = F(3, 2)
    a = alpha**2
    count = 0
    for u, z, c in product((F(2, 3), F(3, 2)), (F(1, 3), ONE, F(4, 3)),
                           (-F(3, 4), ZERO, F(2, 3))):
        # At X=0 the nodal strengths for powers 1,2 are j2 and j3.
        j2, j3 = u**2 / 16, u**3 / 32
        j, m = j2 + j3, 2*j2 + 3*j3
        A = j/(alpha*u)
        Au = (j2 + 2*j3)/(alpha*u*u)
        v = 2*(c + 1)/u
        D = 2*(z - j) - z*z + 2*a*(1 - c*c)
        assert D > 0
        # Use ratios to w or w^2, avoiding square roots.
        P_w = -z/(alpha*u)
        inv_w2 = D/(a*u*u)
        vdot_w = (inv_w2 + P_w**2 - v*v/2 + 2*A*P_w)/2
        wdot_w2 = v/2
        Pdot_w2 = -Au - v*A/2
        assert P_w + A + alpha*u*(vdot_w + v*v/2 - A*P_w) - alpha*v == 0
        log_s_prime = 1 + alpha*u*P_w
        dz = -alpha*u*(P_w + u*(Pdot_w2 - P_w*wdot_w2))
        dc = (u*v + u*u*vdot_w)/2
        dD = 2*D*(1 - u*wdot_w2)
        assert dz == m - c*(z - j)
        assert 2*a*dc == D + (z - 1)*(z - j)
        assert dD == -2*c*D
        assert dD == 2*(dz - m*log_s_prime) - 2*z*dz - 4*a*c*dc
        assert 2*a*dc + (1 - j)*log_s_prime == D + (z - 1)**2
        count += 1
    print("Central launch equations, conserved momentum and monotonicity:", count, "jets")


def check_positive():
    """Expand both derivative corrections with exact remainders."""
    a, n, count = F(7, 5), 3, 0
    for s, W, c in product((F(2), F(5), F(100)), (F(-2), ZERO, F(7, 3)),
                           (-F(1, 2), F(1, 3))):
        J = s**2 + s**3
        p = (2*s**2 + 3*s**3)/J
        D = 1 + 2*a + 2*J - W**2 - 2*a*c**2
        assert D > 0
        dJ = p*W*J
        dW = (p+c)*J - c*(W-1)
        dc = (D + W**2 - W - J*W)/(2*a)
        dD = -2*c*D
        assert 2*W*dW + 4*a*c*dc + dD == 2*dJ
        dL = 2*a*dc + (1+J)*W
        assert dL == D + W**2
        dU = dW/J - W*dJ/J**2
        dV = 2*W*dW/J**2 - 2*W**2*dJ/J**3
        dH = (dW*c + W*dc)/J - W*c*dJ/J**2
        dR = dH/J - W*c*dJ/J**3
        E = p - c*(W-1)/J - p*W**2/J
        eH = E*c + W*(D + W**2 - W)/(2*a*J)
        eR = eH/J - p*W**2*c/J**2
        eU = c/J + (n-p)*W**2/J
        eV = 2*W*E/J
        assert dL + a*dH == J + D/2 + (1+2*a)/2 + a*eH
        assert dU == p + c - (c*W + n*W**2)/J + eU
        assert dV == 2*W*c/J + eV
        assert dR == (c**2 - W**2/(2*a))/J + eR
        dB = dU + dV/2 - n*a*dR
        error = p - n + eU + eV/2 - n*(1+2*a)/(2*J) - n*a*eR
        assert dD/D + 2*dB == n*D/J + 2*error
        count += 1
    print("Positive-slope derivative cancellations with exact residuals:", count, "jets")


def main():
    check_positive()
    check_launch()
    jets = 0
    for h, Q, QY in product((F(-3), ZERO, F(7, 2)), repeat=3):
        check_jet(F(5, 3), F(2, 7), h, Q, F(4, 9), QY, -ONE, F(8, 3))
        jets += 1
    print("Metric, determinant, Killing row and gradient:", jets, "rational jets")
    for q in (2, 3, 6, 17, 99, 577):
        witness(q, F(9, 8))
    print("Null Killing equation and exact affine law: 6 rational witnesses")
    q, m = 3, 2
    for _ in range(10):
        assert q*q - 2*m*m == 1
        bracket(q, ONE)
        q, m = 3*q + 4*m, 2*q + 3*m
    print("Fixed Pell family: 10 exact brackets, 100 bisections each")
    for t in (1, 2, 4, 10, 100, 1000, 10000):
        d, m, M = 8*t, (20*t*t - 2)//3, 1 + 10*t*t
        a = (1 + F(2*m*m, d*d))/4
        assert 9*a == 1 + F(2*M*M, d*d)
        lo, hi = bracket(2, a)
        # alpha^2 s_*^2 for amplitude 1 lies between these values
        # after squaring. The limit for the squared quantity is 1/36.
        def scale(y):
            return a/(4*a - 1) * (y/(2 + y))**2
        assert F(1, 36) < scale(lo) < scale(hi)
        if t >= 10:
            assert scale(hi) < F(1, 36) + F(1, t*t)
        if t in (1, 10, 10000):
            floor = (lo * 10**12).__floor__()
            assert hi * 10**12 < floor + 1
            print(f"D={d}: {floor}/10^12 < r/alpha < {floor+1}/10^12")
    print("Seven cover checks passed. Existence for mixtures and timelike fall use proof.")


if __name__ == "__main__":
    main()
