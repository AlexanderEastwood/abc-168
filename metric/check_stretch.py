"""Exact checks for the two tidal limits and the transverse launch variation."""
from fractions import Fraction as F
from itertools import product
from math import prod

if not __debug__:
    raise SystemExit("Checks require assertions.")


def moments(p):
    assert all(x >= 0 for x in p.values())
    return tuple(sum(x*q**d for q, x in p.items()) for d in range(3))


pure = {17: F(1)}
mix = {3: F(41,48), 99: F(7,48)}
assert moments(pure) == (1, 17, 289)
assert moments(mix) == (1, 17, 289+1148)
print("Same trace at mean 17, second-moment gap 1148")

weights = (3, 17, 99, 577)
v = {q: F(1, prod(q-r for r in weights if r != q)) for q in weights}
factor = F(1,8)/max(map(abs, v.values()))
p1, p2 = ({q:F(1,4)+sign*factor*v[q] for q in weights} for sign in (-1, 1))
assert moments(p1) == moments(p2) and p1 != p2
print("Distinct four-mode mixtures with identical moments:", moments(p1))

for p, c in product((pure, mix, p1, p2), (F(11,10), F(6,5), F(5,4))):
    mass, mean, second = moments(p)
    assert mass == 1
    j = c/(mean+c)
    a = (F(1,2)-j)/(c*c-1)
    assert a > 0 and all(a*q*q > 1 for q in p)
    m, n2 = mean*j, second*j
    assert m == c*(1-j)
    assert j == F(1,2)+a*(1-c*c)
    K = n2 + c*m + (j*j-2*j)/(2*a)
    I, J = 1/(2*a*c*c), K/(c*c)
    # Square-root-free checks after recovering positive c.
    assert J == mean/c - j*(2-j)/(2*a*c*c) + j*(second-mean**2)/(c*c)
    assert 1/(2*a*I) == c*c
    assert c*(1-j)/j == mean
    assert (J*c*c-c*m-(j*j-2*j)/(2*a))/j == second
print("Twelve rational limiting orbit and inverse tests passed")

cases = 0
for s, u, w, c, z, a in product((F(1,3), F(2,3)), (F(2,5), F(3,4)),
                                (F(1), F(9,7)), (F(-1,2), F(2,3)),
                                (F(-1,4), F(5,6)), (F(1), F(9,4))):
    js = {3:s**3/3, 17:s**17/7}
    j = sum(js.values())
    m = sum(q*t for q,t in js.items())
    n2 = sum(q*q*t for q,t in js.items())
    v = 2*(c+1)/u
    D = a*(u/w)**2
    syy = sum(-q*t/u for q,t in js.items())
    dsyy = sum(-q*(q-1)*t/u**2 for q,t in js.items())
    fyy = j*j/(a*u*u)
    electric = w*w*(dsyy+v*syy/2-fyy/2)+w*w*j*z/(a*u*u)
    K = n2+c*m+(j*j-2*j*z)/(2*a)
    assert electric == -a*K/D
    # Independent angular momentum equation differentiated in Y.
    # P_Y'= -w^2 (A_Y,u + v A_Y/2 + curl A_X/2) - w curl P_X.
    coeff = sum(t*(q*(q-1)+q*u*v/2+j/(2*a)-z/a) for q,t in js.items())
    assert coeff == K
    cases += 1
print("Algebraic tidal versus angular acceleration checks:", cases)
for q in weights:
    assert (q*q-1)**2 > 3*(1+F(q*q,2))
print("Positive transverse coefficients on first four Pell rungs")
