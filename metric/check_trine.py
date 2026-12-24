"""Exact checks for the local optimum using three randomized messages."""
from fractions import Fraction as F
from itertools import product


def mul(a, b):
    return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(len(a))]


def root(a):
    assert a[0] == 4
    b = [F(2)]
    for k in range(1, len(a)):
        b.append((a[k]-sum(b[i]*b[k-i] for i in range(1, k)))/4)
    assert mul(b, b) == a
    return b


def series():
    # Twice the residual 2*(r_* + t*b - L).
    def residual(e):
        z = [F(0)]*2 + mul(e, e)
        x = root([u-v for u, v in zip(e, z)])
        y = root([F(4)]+[5*w/4 for w in e[1:]])
        target = root([F(4), F(0), F(-4)]+[F(0)]*(len(e)-3))
        return [a+2*b-c for a, b, c in zip(x, [F(0)]+y, target)]

    e = [F(4)]+[F(0)]*10
    for k in range(1, len(e)):
        e[k] = -4*residual(e)[k]
    assert not any(residual(e))
    assert e[:5] == [4, -16, 68, -320, 1620]
    print("E through degree ten:", " ".join(map(str, e)))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def triangles():
    # Rational triangles (a,0), (-b,c), (-b,-d) around zero.
    total = 0
    for a, b, c, d in product(range(1, 5), repeat=4):
        v = [(a, 0), (-b, c), (-b, -d)]
        mu, dist2, perp2, weights = [], [], [], []
        for j in range(3):
            side = sub(v[j-1], v[j-2])
            n = (-side[1], side[0])
            B = dot(n, v[j-1])
            m = F(B, B-dot(n, v[j]))
            assert 0 < m < 1
            mu.append(m)
            weights.append((1-m)**2/m)
            dist2.append(F(B**2, dot(n, n)))
            perp2.append(F(dot(side, v[j])**2, dot(side, side)))
        assert sum(mu) == 1 and sum(weights) >= 4
        assert sum(m*dot(z, z) for m,z in zip(mu,v)) == (
            dot(weights, dist2) + dot(mu, perp2))
        total += 1
    print(total, "triangle second-moment identities")


def unit(w):
    return 2*w/(1+w*w), (1-w*w)/(1+w*w)


def settings():
    total, exterior = 0, 0
    # t and L rational. Enclose E by dyadic bisection in the parameter
    # v for which t*sqrt(E) = 2v/(1+v^2), keeping r_* rational as well.
    for j in (32, 40, 64, 128, 256, 512):
        u = F(1, j)
        t, L = unit(u)
        assert 0 < t <= F(1, 16)
        def data(v):
            y, z = unit(v)
            E, r = (y/t)**2, y*z/(2*t)
            assert 4*r*r == E*(1-t*t*E)
            b2 = 5*E/4-1
            assert r < L and b2 > 0
            return E, r, t*t*b2-(L-r)**2
        lo, hi = 7*t/8, t
        assert data(lo)[2] < 0 < data(hi)[2]
        for _ in range(44):
            v = (lo+hi)/2
            if data(v)[2] < 0:
                lo = v
            else:
                hi = v
        E, r, margin = data(hi)
        assert 3 < E < 4 and margin >= 0 and E-data(lo)[0] < F(1, 2**40)
        assert r > F(17, 20)
        # Test a channel within the exact upper bracket at fixed launch
        # radii and directions, including small outward deviations.
        for i, k in product(range(11), range(-6, 7)):
            w = u*(1-i*t/8) if i < 10 else F(0)
            y, z = unit(w)
            p, (s, c) = (y/t)**2, unit(k*t)
            X, Y = y*z*c/t, y*z*s/t
            assert 0 <= p <= 1
            assert X*X+Y*Y == p*(1-t*t*p)
            if X > r:
                exterior += 1
                assert Y*Y <= 3*r*r
                d = (X-r)/t
                H = E*Y/(4*r)-p*c*s
                A, B = 5*E/4-p*c*c, 7*E/4-p*s*s
                assert B > 0 and p*(A*B-H*H) >= d*d*B
                assert L*L-X*X >= F(7, 10)*(1-p+s*s)
            else:
                # In this sector the other edges are not violated.
                assert 2*r+X >= 0 and (2*r+X)**2 >= 3*Y*Y
                assert E-p > 0
            total += 1
    assert 0 < exterior < total
    print("6 rational boost brackets narrower than 2^-40 for E")
    print(total, "Bell tests including", exterior, "outside points")


def interval_constants():
    """Rational coefficient bounds for the explicit trine interval."""
    t, u = F(1,200), F(61,100)
    assert 1 / (F(15,4)-1) < u*u
    a, C = F(95,100), F(418,100)
    assert 1-t*t > (a+4*t)**2
    assert 4/(1-4*t/a) < C
    assert C/a**2 < 5 and C*5 < 21
    assert C/4 < F(103,100)**2 and C-4*a*a < 1
    f, g = F(101,100), 1/(1-21*t*t)
    assert (1-4*t*t*25)*f*f >= 1
    assert g**2 <= f and g**3 <= F(102,100)
    assert f*f*8*C < 36 and 2*f*f*F(706,100)**2 < 110
    assert 6/a < 7 and 7/a < 8 and C/a < 5
    assert 25*t*t*8**2/4 <= F(1,100)
    assert 8*f <= F(81,10)
    assert 1+5/a < 7
    assert (25*f*t*t*6+1)/a < 2 and 7*(25*f*t*t*6+1)<8
    assert 8+5*u*u < 10 and 8+2*u*u < 9 and 5*t*u < F(1,2)
    assert 25*(18*t)**2/4+144*t*u <= 1 and 90*t*u < 1
    assert 8*C/(4*a)**2 < 4
    assert 2*C/4+(5+F(103,100))*F(103,100)/2 <= 6 and C/4+7*6 < 44
    assert g/4+f*t*t*44+7*25*F(102,100)*t**4*110+7 < 8
    assert 1+(16+8*u*u)/F(99,100) < 21 and 21*F(81,10)<1/t
    print("Explicit optimality interval through 1/200: rational bounds pass")


if __name__ == "__main__":
    series()
    triangles()
    settings()
    interval_constants()
