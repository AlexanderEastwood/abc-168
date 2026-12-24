"""Rational checks for the scalar sampling theorem."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def P(t, b, K, lam):
    return lam * (t*t + 4*b*t - 8*b*b) / 3 + t - 2*b - K/2


def jet(n, b, K, J, U):
    """Taylor coefficient of G at t=1 with Lambda=0 and U=m sqrt(1-b)."""
    q = 1-b
    poly = [q*(1-2*b-K/2), 1-2*b-K/2+q, 1]
    c = poly[n] if n < 3 else Q(0)
    a = q
    for i in range(1, n+1):
        a *= (Q(5, 2)-i)/(i*q)
    c += U*a
    for k, r in enumerate([q, 1+2*q, 2+q, 1]):
        if k <= n:
            c += J*r*(-1)**(n-k)/(1+Q(7, 5))**(n-k+1)
    return c


def gap(n, K=Q(0), J1=Q(0), J2=Q(0), U1=Q(0), U2=Q(0)):
    return jet(n, Q(0), K, J1, U1)-jet(n, Q(1, 10), K, J2, U2)


# Solve the contact conditions with exact rational Gaussian elimination.
M = [[gap(n, *(Q(i == j) for i in range(5)))-gap(n) for j in range(5)]
     + [-gap(n)] for n in range(5)]
det = Q(1)
for i in range(5):
    pivot = M[i][i]
    assert pivot
    det *= pivot
    M[i] = [s/pivot for s in M[i]]
    for j in range(5):
        if i != j:
            M[j] = [s-M[j][i]*w for s, w in zip(M[j], M[i])]
assert det == -Q(29, 214990848)
params = [v[-1] for v in M]
assert params == [Q(625, 464), Q(52497, 1856), Q(25881, 928), 0, Q(3969, 2320)]
K, J1, J2, U1, U2 = params
assert 1-K/2+U1 == Q(303, 928)
assert 1-Q(1, 5)-K/2+U2 == Q(1705, 928)
assert [gap(n, *params) for n in range(6)] == [0]*5+[Q(6125, 801792)]
print("PASS exact order-five contact, determinant and strict positivity")

count = 0
for x, q, B in product((Q(1, 4), Q(1), Q(3)), (Q(1, 2), Q(1)), (Q(1), Q(4))):
    derivative = ((x+B)*(3*B-5*x)-2*(x+q)*(3*B-5*x)-2*(x+q)*(x+B))
    assert derivative == 3*x*x+(8*q-10*B)*x+3*B*B-8*q*B
    y = 3*B/5
    assert 3*y*y+(8*q-10*B)*y+3*B*B-8*q*B < 0
    count += 1
print("PASS", count, "derivative and branch checks")

count = 0
for b, L, K, J, m, x, a in product((Q(0), Q(1, 10)), (Q(0), Q(7, 5)),
                                  (Q(1, 3), Q(3)), (Q(0), Q(8)), (Q(0), Q(4)),
                                  (Q(1), Q(4)), (Q(1, 3), Q(5))):
    def fields(scale):
        z = x*scale
        B, A, k = b*scale**2, L*scale**2, K*scale**2
        t = B+z*z
        F = (P(t, B, k, Q(0))+m*scale*z)/t
        G = (t-B)*(t*F+J*t*t/(t+A))
        return F, G, (t+A)*G/t**2

    f0, g0, rate0 = fields(Q(1))
    f1, g1, rate1 = fields(a)
    assert f0 == f1 and g1 == a**4*g0 and rate1 == a*a*rate0
    if b:
        lam = -(4*b+K/2)/(8*b*b)
        assert P(b, b, K, lam) == -b/2-7*K/16 < 0
        assert 2*b*lam+1 < 0
    h, delta = x, a
    d = ((h+delta)+K*(h+delta)**2-h-K*h*h)/delta-1
    assert h+d*h*h/(2*h+delta) == h+K*h*h
    count += 1
print("PASS", count, "scale, gap and linearized exclusion checks")
