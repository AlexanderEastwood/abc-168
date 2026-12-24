"""Two-polarization pulses. Extends the algebra in check_commonwave.py."""
from fractions import Fraction as Q
from itertools import product


# Laurent polynomials in u,r,x,y,t,h,h₁,h₂,h₃,j,j₁,j₂,j₃,E. E represents exp(-2H).
zero = (0,)*14


def shift(a, b):
    return tuple(i+j for i, j in zip(a, b))


class Poly(dict):
    def __add__(self, other):
        result = Poly(self)
        if not isinstance(other, Poly):
            other = Poly({zero: other})
        for m, c in other.items():
            result[m] = result.get(m, 0)+c
            if not result[m]:
                del result[m]
        return result

    __radd__ = __add__

    def __mul__(self, other):
        if not isinstance(other, Poly):
            other = Poly({zero: other})
        result = Poly()
        for m, c in self.items():
            for n, d in other.items():
                a = shift(m, n)
                result[a] = result.get(a, 0)+c*d
                if not result[a]:
                    del result[a]
        return result

    __rmul__ = __mul__

    def __neg__(self):
        return (-1)*self

    def __sub__(self, other):
        return self + (-other)

    def d(self, i):
        explicit, weight = Poly(), Poly()
        for m, c in self.items():
            if m[i]:
                p = list(m)
                p[i] -= 1
                explicit += Poly({tuple(p): c*m[i]})
            if i == 0:
                # Differentiate the profile and its derivatives through order three.
                assert not m[8] and not m[12]
                for j in (5, 6, 7, 9, 10, 11):
                    if m[j]:
                        p = list(m)
                        p[j] -= 1
                        p[j+1] += 1
                        explicit += Poly({tuple(p): c*m[j]})
            if m[-1]:
                weight[m] = c*m[-1]
        return explicit - 2*weight*H.d(i) if weight else explicit


def monomial(i, exponent=1):
    return Poly({tuple(exponent if j == i else 0 for j in range(len(zero))): 1})


u, r, x, y, t, h, hp, hpp, hppp, b, bp, bpp, bppp, E = map(monomial, range(len(zero)))
H = t*(h*(x*x-y*y)+2*b*x*y)
K = r*r+2*r*H.d(0)
J = range(4)


def matrix():
    return [[Poly() for _ in J] for _ in J]


g, inv = matrix(), matrix()
g[0][0], inv[1][1] = K, -K
for m in (g, inv):
    m[0][1] = m[1][0] = Poly({zero: -1})
g[2][2] = g[3][3] = r*r*E
inv[2][2] = inv[3][3] = monomial(1, -2)*monomial(13, -1)
for i, j in product(J, repeat=2):
    assert not (sum(g[i][a]*inv[a][j] for a in J)-int(i == j))

G = {(i, j, k): Q(1, 2)*sum(inv[i][a]*(g[a][j].d(k)+g[a][k].d(j)-g[j][k].d(a))
                              for a in J) for i, j, k in product(J, repeat=3)}
R = {(i, j, k, l): G[i, l, j].d(k)-G[i, k, j].d(l)
     + sum(G[i, k, a]*G[a, l, j]-G[i, l, a]*G[a, k, j] for a in J)
     for i, j, k, l in product(J, repeat=4)}
for j, l in product(J, repeat=2):
    assert sum(R[i, j, i, l] for i in J) == 3*g[j][l]

mixed = h*bp+b*hp
diagonal = h*hp-b*bp
plus = -2*r*t*hp - 4*r*t*t*(diagonal*(x*x-y*y)+2*mixed*x*y)
cross = -2*r*t*bp - 4*r*t*t*(mixed*(x*x-y*y)-2*diagonal*x*y)
wave = {(2, 2): plus, (2, 3): cross, (3, 2): cross, (3, 3): -plus}
for i, j, k, l in product(J, repeat=4):
    C = sum(g[i][a]*R[a, j, k, l] for a in J)-g[i][k]*g[j][l]+g[i][l]*g[j][k]
    row, col = sorted((i, j))
    row2, col2 = sorted((k, l))
    expected = wave.get((col, col2), Poly()) if row == row2 == 0 else Poly()
    assert C == (1 if (i < j) == (k < l) else -1)*expected
print("Two profiles: inverse, 16 Ricci and 256 Riemann identities")

def first(p):
    assert all(m[4] > 0 for m in p)
    return sum((Poly({m[:4]+(0,)+m[5:13]+(0,): c})
                for m, c in p.items() if m[4] == 1), Poly())

assert first(-2*plus*inv[2][2]) == 4*hp*monomial(1, -1)
assert first(2*cross*inv[2][2]) == -4*bp*monomial(1, -1)
print("Chiral shape at first order: 4(h' - i b')/r")

from math import factorial

# The cutoff is identically one near u=0.
for k in range(1, 7):
    coeffs = [Q(0)]*k+[Q(1, factorial(k))]
    for j in range(6):
        coeffs = [i*c for i,c in enumerate(coeffs) if i]
        assert (coeffs[0] if coeffs else 0) == int(j == k-1)
print("Six monomials select leading profile derivatives of orders 0 through 5")

# All quantities scaled by the time from the initial slice to the event.
R0, delta = Q(11, 10), Q(1, 20)
dirs = [(0,0,1), (0,0,-1), (1,0,0)]
for a in dirs:
    for b0 in dirs:
        if a == b0:
            continue
        assert R0**2*sum((s+t)**2 for s,t in zip(a,b0)) < 4*(1-2*delta)**2
speed = Q(21,20)
assert R0-speed*(1+Q(1, 50)) > Q(1, 50)
print("Three incoming caps disjoint with Taylor margin, strict cone reaches past event")
