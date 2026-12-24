"""Robinson-Trautman example. Exact symbolic metric check, standard library only."""
from fractions import Fraction as Q
from itertools import product


# Laurent polynomials in u,r,x,y,t,h,h₁,h₂,h₃,E. E represents exp(-2H).
zero = (0,)*10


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
                assert not m[8]
                for j in (5, 6, 7):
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


u, r, x, y, t, h, hp, hpp, hppp, E = map(monomial, range(len(zero)))
H = t*h*(x*x-y*y)
K = r*r+2*r*H.d(0)
J = range(4)


def matrix():
    return [[Poly() for _ in J] for _ in J]


g, inv = matrix(), matrix()
g[0][0], inv[1][1] = K, -K
for m in (g, inv):
    m[0][1] = m[1][0] = Poly({zero: -1})
g[2][2] = g[3][3] = r*r*E
inv[2][2] = inv[3][3] = monomial(1, -2)*monomial(9, -1)
for i, j in product(J, repeat=2):
    assert not (sum(g[i][a]*inv[a][j] for a in J)-int(i == j))

G = {(i, j, k): Q(1, 2)*sum(inv[i][a]*(g[a][j].d(k)+g[a][k].d(j)-g[j][k].d(a))
                              for a in J) for i, j, k in product(J, repeat=3)}
R = {(i, j, k, l): G[i, l, j].d(k)-G[i, k, j].d(l)
     + sum(G[i, k, a]*G[a, l, j]-G[i, l, a]*G[a, k, j] for a in J)
     for i, j, k, l in product(J, repeat=4)}
for j, l in product(J, repeat=2):
    assert sum(R[i, j, i, l] for i in J) == 3*g[j][l]

plus = -2*r*t*hp*(1+2*t*h*(x*x-y*y))
cross = 8*r*t*t*h*hp*x*y
wave = {(2, 2): plus, (2, 3): cross, (3, 2): cross, (3, 3): -plus}
for i, j, k, l in product(J, repeat=4):
    C = sum(g[i][a]*R[a, j, k, l] for a in J)-g[i][k]*g[j][l]+g[i][l]*g[j][k]
    a, b = sorted((i, j))
    c, d = sorted((k, l))
    expected = wave.get((b, d), Poly()) if a == c == 0 else Poly()
    assert C == (1 if (i < j) == (k < l) else -1)*expected
print("Exact Laurent identities: inverse, 16 Ricci and 256 Riemann components")

# First variation of U on the entire patch. E = 1 at t = 0 and
# a and b have no constant term in t.
def first(p):
    assert all(m[4] > 0 for m in p)
    return sum((Poly({m[:4]+(0,)+m[5:9]+(0,): c})
                for m, c in p.items() if m[4] == 1), Poly())


amplitude = first(-2*plus*inv[2][2])
assert not first(cross*inv[2][2])
for derivative in (hp, hpp, hppp):
    assert amplitude == 4*derivative*monomial(1, -1)
    if derivative != hppp:
        amplitude = amplitude.d(0)
print("General profile: first variation and its first two retarded-time derivatives")


# Special case h = u^2/4 at u=x=y=0, r=E=1. Leave t symbolic.
def center(p):
    return sum((monomial(4, m[4])*c*Q(1, 2)**m[7] for m, c in p.items()
                if m[0] == m[2] == m[3] == m[5] == m[6] == m[8] == 0), Poly())


for coeff, slope in ((plus, -t), (cross, Poly())):
    A = coeff*inv[2][2]
    assert not center(A)
    assert [center(A.d(i)) for i in J] == [slope, Poly(), Poly(), Poly()]
print("At the central event the two frame coefficients vanish, slopes -t and 0")

# Real and imaginary coefficients below are small Gaussian integers or dyadics.
def mul(a, b):
    return [[sum(a[i][k]*b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def add(a, b, scale=1):
    return [[p+scale*q for p, q in zip(row, line)] for row, line in zip(a, b)]


v = (1, 1j, 0)
I = [[int(i == j) for j in range(3)] for i in range(3)]
O = [[0]*3 for _ in range(3)]
# The frame Weyl tensor is the bilinear combination of du wedge e^a,
# a = 1,2 with transverse matrix [[a,b],[b,-a]].
du = (1, 0, 0, -1)
pairs = ((2, 3), (3, 1), (1, 2), (0, 1), (0, 2), (0, 3))
wedges = [(du[i]*(j == 1)-du[j]*(i == 1), du[i]*(j == 2)-du[j]*(i == 2))
          for i, j in pairs]
for a, b in product(range(-2, 3), repeat=2):
    W = [[(a-1j*b)*z*w for z in v] for w in v]
    Cframe = [[a*(p*m-q*n)+b*(p*n+q*m) for m, n in wedges] for p, q in wedges]
    for i, j in product(range(3), range(6)):
        # Raising 0i adds a minus sign.
        chiral = -Cframe[i][j]-1j*Cframe[i+3][j]
        assert chiral == (1 if j < 3 else -1j)*W[i][j % 3]
    N = add(W, I, -1)
    P = add(O, W, -2)
    S = add(P, I, -2)
    psi = add(O, N, 0.5)
    assert mul(W, W) == O and mul(N, N) == add(I, P)
    assert mul(S, N) == add(I, I) and mul(psi, S) == I
    for c in (-1, 0, 0.75, 1, 2):
        inverse_M = add(add(add(O, I, 1-c), psi, 3-4*c), mul(psi, psi), 3-4*c)
        assert inverse_M == add(O, I, 0.25)
print("25 nilpotent blocks, 125 minimal polynomial metric checks")
