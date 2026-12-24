"""Check the Ricci clock's leading coefficients, including signs and damping."""
from fractions import Fraction as F
from itertools import product
from math import isqrt


if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def root(q):
    s = F(isqrt(q.numerator), isqrt(q.denominator))
    assert s*s == q
    return s


count = 0
for i, a, ell, k, J, B, H in product(range(-13, 14), [F(5, 3), F(9, 4)],
                                    [F(2, 7), F(7, 3)], [F(1, 2), F(5, 4)],
                                    [F(1, 19), F(-1, 31)], [F(3, 7), F(16, 3)],
                                    [F(1, 3), F(5, 3)]):
    t = F(i, 8)
    c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    C, S = c*c-s*s, 2*c*s
    assert C and C*C+S*S == 1
    q = ell**2/a**2
    M = a*F(4, 3)
    e2A = 1/k**2
    l = k
    sigma = F(4, 7)
    gamma = sigma*ell**2
    inertia = sigma + 2*gamma/a**2
    au = a*H/(2*k)
    damping = sigma*a*au/(a*a*inertia)
    dB = e2A*sigma*M/(2*inertia*a**4)-damping*B
    eta = H/(2*(1+2*q))
    assert k*damping == eta
    # Leading factors from the null derivatives of latitude.
    I = 13*J
    chi_v = -C*B*I
    chi_u = -C*dB*J
    latitude = -C*B*J
    q_pp = ell**2*l**2*chi_v**2
    q_pm = ell**2*l*k*chi_v*chi_u
    b_minus = q_pm/root(q_pp)
    int_plus = root(q_pp)*J/(l*I)
    int_gap = ell**2*M*abs(J)/(l*a**4)
    offdiag = 2*q*S*latitude
    int_time = ell*abs(latitude)
    X = 2*(1+2*q)*abs(b_minus+eta*int_plus)/int_gap
    Y = abs(offdiag)/(2*q*int_time)
    assert X == abs(C)/ell and Y == abs(S)/ell
    assert X*X/(X*X+Y*Y) == C*C
    assert 1/(X*X+Y*Y) == ell**2
    count += 1
print("Exact Ricci clock coefficient checks:", count)
print("PASS")

# The worldline's conserved base momentum can be detected without
# knowing the action constants. Use x = sqrt(R/2) with kappa*sigma = 4.
for mu, p in product((0, 1, F(-1, 2)), (0, 1, F(2, 3))):
    line = []
    for a in (F(2), F(7, 2)):
        lam = -F(3, 2)/a**4
        x = 2/a
        f = 4+mu/a-F(3, 2)/a**2
        H2 = (f+p*p)/a**2
        line.append((x, (H2-x*x-lam)/x**2))
    (x,y),(z,w) = line
    assert (x*w-z*y)/(x-z) == F(p*p,4)
print("PASS pre-contact intercept for 9 momenta and masses")
