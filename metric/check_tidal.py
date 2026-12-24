"""Check local curvature, linear response and sample separation using rationals."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def curvature(alpha, modes, u, v, w, px, py):
    # Coordinates 0,1,2,3 = u,v,X,Y. At X=Y=0 each mode supplies
    # (power, value of f at zero, first derivative of f at zero).
    ix = range(4)
    xy = (2, 3)

    @lru_cache(None)
    def curl(*d):
        if 1 in d:
            return F(0)
        h, r, s = (d.count(t) for t in (0, 2, 3))
        z = F(0)
        for j, value, slope in modes:
            if j < h:
                continue
            l = alpha*(j+1)
            k2 = l*l-1
            assert k2 > 0
            z += (prod(j-i for i in range(h))*u**(j-h)
                  *l**r*(-k2)**(s//2)*(slope if s % 2 else value))
        return z

    def A(i, *d):
        return -curl(3, *d) if i == 2 else curl(2, *d)

    def field(*d):
        square = sum(curl(*(k for k, bit in zip(d, mask) if bit))
                     *curl(*(k for k, bit in zip(d, mask) if not bit))
                     for mask in product((0, 1), repeat=len(d)))
        return (square - {(): v*v, (1,): 2*v, (1, 1): F(2)}.get(d, 0))/2

    @lru_cache(None)
    def g(i, j, *d):
        if i > j:
            return g(j, i, *d)
        if i == j == 0:
            return field(*d)
        if i == 0 and j in xy:
            return A(j, *d)
        if d:
            return F(0)
        return F(-1 if (i, j) == (0, 1) else int(i == j and i in xy))

    def gi(i, j):
        if i == j == 1:
            return sum(A(k)**2 for k in xy)-field()
        if i > j:
            return gi(j, i)
        if i == 1 and j in xy:
            return A(j)
        return F(-1 if (i, j) == (0, 1) else int(i == j and i in xy))

    assert all(sum(gi(i, k)*g(k, j) for k in ix) == int(i == j)
               for i, j in product(ix, repeat=2))

    @lru_cache(None)
    def gamma(i, j, k):
        return sum(gi(i, t)*(g(t, k, j)+g(t, j, k)-g(j, k, t))
                   for t in ix)/2

    @lru_cache(None)
    def dg(i, j, k, p):
        return sum(gi(i, t)*((g(t, k, j, p)+g(t, j, k, p)-g(j, k, t, p))/2
                   - sum(g(t, l, p)*gamma(l, j, k) for l in ix)) for t in ix)

    @lru_cache(None)
    def riemann(i, j, k, l):
        # Differentiate the connection, then lower the first index.
        return sum(g(i, t)*(dg(t, l, j, k)-dg(t, k, j, l)
                   + sum(gamma(t, k, r)*gamma(r, l, j)
                         - gamma(t, l, r)*gamma(r, k, j) for r in ix))
                   for t in ix)

    for i, j in product(ix, repeat=2):
        ric = sum(gi(k, l)*riemann(k, i, l, j)
                  for k, l in product(ix, repeat=2))
        assert 2*ric == int(i == j and i in xy)-g(i, j)

    p = [px, py]
    d = [A(i)+p[i-2]/w for i in xy]
    jp = [-py, px]
    vv = (1+px*px+py*py+w*w*field()+2*w*(px*A(2)+py*A(3)))/(2*w)
    V = [w, vv, px, py]
    E = [[F(0), F(0)], [F(0), F(0)]]
    for i, j in product(xy, repeat=2):
        a, b = i-2, j-2
        L = [0, d[a], int(i == 2), int(i == 3)]
        R = [0, d[b], int(j == 2), int(j == 3)]
        # Compute the electric block before rotating the two angular axes.
        direct = sum(L[k]*V[l]*R[m]*V[n]*riemann(k, l, m, n)
                     for k, l, m, n in product(ix, repeat=4))
        sym = (A(i, j)+A(j, i))/2
        sym_u = (A(i, j, 0)+A(j, i, 0))/2
        E[a][b] = (w*w*(sym_u+v*sym/2-field(i, j)/2
                       + int(i == j)*curl()**2/4+d[a]*d[b]/2)
                   + w*(curl(i)*jp[b]+curl(j)*jp[a])/2)
        assert direct == E[a][b]
    assert 2*(E[0][0]+E[1][1]) == px*px+py*py
    assert E[0][1] == E[1][0]
    return (E[0][0]-E[1][1])/2, E[0][1]


for alpha, modes in [(F(1), ((2, 1, -2), (16, 3, 7))),
                     (F(1), ((2, -4, 3), (98, 1, -1))),
                     (F(3, 2), ((1, 4, 5), (3, -2, 1)))]:
    curvature(alpha, modes, F(2, 3), F(3, 2), F(5, 3), F(-4, 7), F(3, 4))
print("PASS Christoffel differentiation, full Ricci, electric block and trace")

# Extract the odd part at fixed zero angular velocity. The electric terms
# other than the symmetric angular derivative are even in the profile here.
u, v, w = F(1, 3), F(2, 5), F(4, 3)
for alpha, j, value, slope in [(F(1), 2, 1, 0), (F(1), 16, 0, 3),
                               (F(1), 98, -5, 2), (F(3, 2), 1, 1, -2)]:
    plus, minus = [curvature(alpha, ((j, s*value, s*slope),), u, v, w, F(0), F(0))
                   for s in (1, -1)]
    l = alpha*(j+1)
    factor = w*w*u**(j-1)*(j+v*u/2)
    assert (plus[0]-minus[0])/2 == -factor*l*slope
    assert (plus[1]-minus[1])/2 == factor*(l*l-F(1, 2))*value
print("PASS general local linear coefficients, including power one")


def exp_minus(x, n):
    val = term = F(1)
    for i in range(1, n+1):
        term *= -x/i
        val += term
    return val


# Odd truncation is a lower bound and even truncation an upper bound
# by the sign of the Taylor remainder for a positive argument.
g = F(29, 5)
r = g*F(15, 16)
lo, hi = F(99, 300), F(101, 300)
first = exp_minus(lo*r, 60)
ratio = exp_minus(lo*r*(g-1), 60)
other = 1-exp_minus(hi, 59)+hi/(g-1)+first*(1+ratio)/(1-ratio)
rho = F(998, 1000)
assert 0 < ratio < 1 and rho*rho < F(288, 289)
assert rho*exp_minus(hi, 59)-first > F(54, 100)
assert other < F(53, 100)
q, m = 3, 2
for _ in range(300):
    Q, n = 3*q+4*m, 2*q+3*m
    assert q*q == 1+2*m*m
    assert Q-1 > g*(q-1) and Q-2 > r*(q-1)
    assert 4*q*q*(q*q-1)*289 >= 288*(2*q*q-1)**2
    q, m = Q, n
print("PASS rational bounds for sample separation, main > 0.54, other < 0.53")


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**k*x*determinant([r[:k]+r[k+1:] for r in rows[1:]])
               for k, x in enumerate(rows[0]))


for n in range(1, 5):
    exponents = [2, 16, 98, 576][:n]
    for start in (1, 5):
        block = [[u**(j-1)*(8*j+(j+2)*u*u) for j in exponents]
                 for u in range(start, start+n)]
        assert determinant(block) > 0
print("PASS derivative minors at distinct positive samples through power 576")
