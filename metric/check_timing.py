"""Exact estimates for free-fall timing, including the all-mode window."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def series(x, n):
    # For nonnegative x, Taylor's remainder for exp(-x) is negative
    # after even n, positive after odd n.
    assert x >= 0
    term = total = F(1)
    for i in range(1, n+1):
        term *= -x/i
        total += term
    return total


def lower(x):
    return series(x, 101)


def upper(x):
    return series(x, 100)


g, a, d = F(29, 5), F(3, 4), F(3, 5)
lo, hi = F(99, 100), F(101, 100)
assert F(94, 100)**2 < F(8, 9)
assert 0 < upper(d*lo) < 1
diagonal = F(94, 100)*lower(a*hi)*(1-upper(d*lo))**2
assert 1/g < 1/(a*lo)
smaller = (d*hi)**2 * (upper(a*lo/g)/g + 1/(g*(g-1)))
ratio = upper(a*lo*g*(g-1))
assert 0 < ratio < 1
larger = upper(a*lo*g)/(1-ratio)
assert diagonal > F(88, 1000) and smaller+larger < F(83, 1000)
print("PASS strict separation, main > 0.088, all others < 0.083")

modes = []
q, m = 1, 0
for _ in range(25):
    q, m = 3*q+4*m, 2*q+3*m
    assert q*q-2*m*m == 1
    if modes:
        assert q-1 > g*modes[-1][0]
    modes.append((q-1, m))
for noise, absolute, rate in product([0, F(1, 15), F(7)], repeat=3):
    e = {i: noise+min(absolute, rate/i) for i, _ in modes}
    for i, j in product(e, repeat=2):
        assert e[i] <= max(1, F(j, i))*e[j]
print("PASS weighted rate and absolute timing windows on 25 successive powers")


# At a point of the reference trajectory take X=0, Y=P_Y=0 and u=s.
# Check the force decomposition with arbitrarily near-saturating cosines.
# Use M=1/sqrt(2), rho=2 so k_i M rho^(-i) is rational.
w, v = F(5, 4), F(1, 7)
for s, z in product([F(1, 7), F(1, 2)], [0, F(1, 100000), F(1, 5), F(2)]):
    z = F(z)
    star_x = star_u = cur_x = cur_u = c = cur_y = D = Du = F(0)
    for i, m in modes[:3]:
        k2 = 2*m*m
        limit = F(m, 2**i)
        p = limit/(1+z*z)
        cosine = F(1, 2**i)*z/(1+z*z)
        deficit = limit-p
        assert cosine**2+p*p/k2 <= F(1, 2*4**i)
        assert cosine**2 <= 2*limit*deficit/k2
        star_x += limit*s**i
        star_u += i*limit*s**(i-1)
        cur_x += p*s**i
        cur_u += i*p*s**(i-1)
        c += cosine*s**i
        cur_y += (i+1)*cosine*s**i
        D += deficit*s**i
        Du += i*deficit*s**(i-1)
    f0 = -w*w*(star_u+v*star_x/2)
    f1 = -w*w*(cur_u+v*cur_x/2-c*cur_y/2)
    assert f1-f0 == w*w*(Du+v*D/2+c*cur_y/2)
    assert (D == 0) == (z == 0)
print("PASS cosine deficit and nonlinear longitudinal forcing on the reference path")


# Leading power example with T=1, P_j=-t^2+D t^j and either
# P_ref=-t^2 or P_ref=-(1-D)t^2. Squaring eliminates all radicals.
# Actual nonlinear matching is also checked in check_selftime.py.
for (j, _), calibrated in product(modes[1:4], [False, True]):
    D = F(1, j*j)
    L = 1-D if calibrated else F(1)
    for t in [F(0), F(1, 3), F(j-1, j), F(1)]:
        x = D*t**(j-2)
        phi2 = t*t*(1-x)/L
        speed2 = (1-j*x/2)**2/((1-x)*L)
        assert -L*phi2 == -t*t + D*t**j
        assert (t*(1-D))**2 <= phi2 <= (t*(1+2*D))**2
        assert (1-j*D)**2 <= speed2 <= (1+j*D)**2
        if t == 1:
            assert (phi2 == 1) == calibrated
            assert speed2 < (1-F(j, 4)*D)**2
print("PASS endpoint constraints and rate factor in the leading-power example")
