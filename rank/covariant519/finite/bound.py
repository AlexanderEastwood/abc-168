"""Computer-assisted sharp bound from Eq. (5.19). Python 3.12, python-flint 0.9.
All determinants, identities and final resultant calculations are exact.
The variables a,b,x,y,z after hom() stand for A,B,X,Y,Z of the proof.
"""

from raw import *
from itertools import combinations
from functools import reduce

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
F = full(3)
for g in gauge():
    assert not any(mv(F, g))
assert (
    det([[v[i] for i in [0, 6, 7, 8, 10, 11, 14, 15, 16, 17]] for v in gauge()])
    == -b * c * z**6
)
W, _ = compact(restrict(F))
print("Ten gauge columns verified through order three, gauge pivot -bc z^6.")


def hom(f):
    m = min(2 * k[0] - k[1] for k, v in f.terms())
    n = min(2 * k[1] - k[0] for k, v in f.terms())
    x0, y0, z0 = [min(k[i] for k, v in f.terms()) for i in range(3, 6)]

    def p(k):
        i, j, _, l, t, w = k
        return (2 * i - j - m, 2 * j - i - n, 0, l - x0, t - y0, w - z0)

    assert all(
        not any([e % 3 for e in p(k)[:2]] + [e % 2 for e in p(k)[3:]])
        for k, v in f.terms()
    )
    return ring.from_dict(
        {
            tuple(e // 3 if h < 3 else e // 2 for h, e in enumerate(p(k))): v
            for k, v in f.terms()
        }
    )


def coeffs(f):
    parts = {}
    for k, v in f.terms():
        h = k[:3] + (0, 0, 0)
        parts.setdefault(k[3:], {})[h] = v
    return {k: ring.from_dict(g) for k, g in parts.items()}


def minor(tail, zeros):
    ids = list(range(8)) + list(tail)
    assert len(ids) == len(set(ids)) == 14
    return det(
        [
            [f.subs({i: 0 for i in range(3, 3 + zeros)}) if zeros else f for f in W[j]]
            for j in ids
        ]
    )


def h(tail, zeros):
    return hom(minor(tail, zeros))


def repl(drop, add):
    return [i for i in range(8, 14) if i not in drop] + list(add)


# One active eigenspace, use the third axis.
def axis():
    N = 12 * a * b - 4 * a - 4 * b - 4
    T = (a * b - 1) ** 2 * z + 4 * (a - 1) ** 2 * (b - 1) ** 2
    assert h((8, 9, 11, 13, 15, 21), 2) == 65536 * (N - z) * (a - b) ** 2 * T
    repeated = h((8, 9, 14, 15, 20, 21), 2).compose(a, a, c, x, y, z)
    assert (
        repeated
        == 131072
        * (a + 1)
        * a**2
        * (a - 1) ** 4
        * ((a + 1) ** 2 * z + 4 * (a - 1) ** 2) ** 2
    )

    def tuned(i):
        f = h(sorted([8, 9, 11, 15, 21, i]), 2)
        return (f / T).compose(a, b, c, x, y, N) / (1835008 * (a - b))

    def g(u, v):
        return (
            u * u * v * v - 12 * u * u * v + 5 * u * u + 11 * u * v * v + u - 6 * v * v
        )

    assert tuned(14) == a * g(a, b) and tuned(17) == b * g(b, a)
    assert tuned(19) == a * b * (a - b) * (5 * a * b - 3 * a - 3 * b + 1)
    assert g(a, b) - g(b, a) == (a - b) * (-23 * a * b + 11 * (a + b) + 1)
    # Without the third block, even all six-by-six choices fail.
    # If the first eight rows were dependent this test alone would
    # not suffice. Verify their generic independence via the 14-row
    # nonzero polynomial above. Rank cannot increase on specialization.
    for rows in combinations(range(8, 20), 6):
        assert not minor(rows, 2)
    print(
        "Axis: five third-order certificates including tuned and repeated cases. All 924 second-order completions vanish."
    )


def plane():
    # Order the active eigenvalues B>1. Here a=A is the unused one.
    P = b * (a - 1) * (2 * a * b - 4 * a + b * b + b)
    R = (a - b) * (4 * a * b - 2 * a - b - 1)
    m = 3 * a * b * (b - 1)
    l = {11: 2 * a * b - b - 1, 13: 2 * a - b * b - b}
    f = {17: 2 * a * a + a * b - 11 * a + 8 * b, 19: 2 * a * a - 11 * a * b + a + 8 * b}
    assert f[17] - f[19] == 12 * a * (b - 1)

    def first(i):
        return h(repl([i], [15]), 1) / (
            65536 * (b - 1) ** (3 if i == 8 else 2) * (b * y + b - 1)
        )

    assert first(8) == R * z - P * y
    u = 8 * a * b * (b - 1) * (b + 1) * (a - 1) * (a - b) * y * (m * y - 1)
    assert first(11).compose(a, b, c, x, R * y, P * y) == u * (a - b) * l[11]
    assert first(13).compose(a, b, c, x, R * y, P * y) == -u * (a - 1) * l[13]
    for i in (11, 13):
        for j in (17, 19):
            g = h(repl([8, i], [15, j]), 1) / (b * y + b - 1)
            deg = max(sum(k[3:]) for k, v in g.terms())
            t = sum(
                v
                * a ** k[0]
                * b ** k[1]
                * R ** k[4]
                * P ** k[5]
                * m ** (deg - sum(k[3:]))
                for k, v in g.terms()
            )
            left = -1 if i == 11 else 1
            mul = {
                (11, 17): b**3 * (a - 1) * (a - b),
                (11, 19): b * (a - b) ** 2,
                (13, 17): b**3 * (a - 1) ** 2,
                (13, 19): b**2 * (a - 1) * (a - b),
            }
            assert (
                t
                == left * 393216 * a * (b + 1) * (b - 1) ** 4 * mul[i, j] * l[i] * f[j]
            )
    assert not minor(range(8, 14), 1)
    print("Plane: three single and four double replacements checked.")


# All components active and distinct. Produce a polynomial identity and
# verify it without relying on any intermediate nonvanishing pivot.
positive = a * x + b * y + z
P0 = h(range(8, 14), 0) / (65536 * (a - 1) * (b - 1) * (a - b) * positive)


# Closed form of the first-order test in the manuscript.
def cyclic_term(u, v, w, x1, x2):
    mixed = u**2 * v**2 - u * v * (u + v) * w + (9 * u * v - 4 * u**2 - 4 * v**2) * w**2
    return (
        u**4 * (v - w) ** 2 * x1**2
        + 4 * u**2 * (v - w) ** 2 * (u * (u + v + w) - 3 * v * w) * x1
        + 2 * u * v * mixed * x1 * x2
    )


assert P0 == (
    cyclic_term(a, b, one, x, y)
    + cyclic_term(b, one, a, y, z)
    + cyclic_term(one, a, b, z, x)
)


# The fully active zero in Table 1 is a transverse crossing along the flow.
def crossing():
    from flint import fmpq
    from math import prod

    args = [fmpq(1, 2), 1, 2, 6, 10, 9]

    def value(f):
        return sum(
            coeff * prod(t**n for t, n in zip(args, k)) for k, coeff in f.terms()
        )

    # A=d1/d3, B=d2/d3, and X,Y,Z are squared wave components.
    pulled = norm(P0.compose(a * a * b, a * b * b, c, x * x, y * y, z * z))
    assert value(pulled) == 0
    assert value(dotpoly(pulled)) == fmpq(-47871, 8)


crossing()
weights = {14: b - 1, 17: 1 - a, 19: b - a}
W0 = [P0, x * P0, y * P0, z * P0] + [
    h(repl([i], [j]), 0) / (131072 * weights[j])
    for i in (9, 10, 12)
    for j in (14, 17, 19)
]
K = sorted(
    set(k for f in W0 for k in coeffs(f)), key=lambda k: (sum(k), k), reverse=True
)
L = [[coeffs(f).get(k, Z) for k in K] for f in W0]
assert len(K) == 19


def simple(v):
    g = reduce(lambda a, b: a.gcd(b), v)
    return [f / g for f in v], g


def enlarge(H):
    L2 = H[:6]
    for r in H[6:]:
        assert all(sum(k) < 3 or not h for k, h in zip(K, r))
        for v in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]:
            sub = {tuple(i + j for i, j in zip(k, v)): h for k, h in zip(K, r) if h}
            L2.append([sub.get(k, Z) for k in K])
    return L2


class Log:
    def __init__(self, terms, den=one):
        fact = reduce(lambda a, b: a.gcd(b), terms.values(), den)
        self.terms = {k: v / fact for k, v in terms.items() if v}
        self.den = den / fact

    def diff(self, c1, other, c2, by):
        g = self.den.gcd(other.den)
        m = c1 * (other.den / g)
        n = c2 * (self.den / g)
        add = {k: m * v for k, v in self.terms.items()}
        for k, v in other.terms.items():
            add[k] = add.get(k, Z) - n * v
        return Log(add, (self.den / g) * other.den * by)

    def shift(self, f):
        return Log({k: v * f for k, v in self.terms.items()}, self.den)


def elim(R, logs, mode=0):
    H = [row[:] for row in R]
    logs = list(logs)
    k = 0
    for j in range(len(H[0])):
        z = [(len(H[i][j]), i) for i in range(k, len(H)) if H[i][j]]
        if not z:
            continue
        i = min(z)[1]
        H[k], H[i] = H[i], H[k]
        logs[k], logs[i] = logs[i], logs[k]
        for i in range(k + 1, len(H)):
            if H[i][j]:
                J = [t * H[k][j] - g * H[i][j] for t, g in zip(H[i], H[k])]
                if any(J):
                    new, g = simple(J)
                    logs[i] = logs[i].diff(H[k][j], logs[k], H[i][j], g)
                    H[i] = new
                else:
                    H[i] = J
        k += 1
    return H[:k], logs[:k]


def all_three():
    H, T = elim(L, [Log({i: one}) for i in range(len(L))])
    assert len(H) == 10
    L2 = enlarge(H)
    t = T[:6] + [j.shift(f) for j in T[6:] for f in [one, x, y, z]]
    H2, G = elim(L2, t)
    s = G[-1]
    # Direct identity. It still holds if the discovery elimination
    # happened to divide by zero on the specialized background.
    assert sum(v * W0[k] for k, v in s.terms.items()) == -positive * s.den
    assert s.den
    V = a * a * b + a * a + a * b * b - 6 * a * b + a + b * b + b
    H0 = s.den / (
        a**3 * b**4 * (a + b + 1) * (b - 1) ** 2 * (a - 1) ** 2 * (a - b) ** 2 * V**2
    )
    assert H0.total_degree() == 17 and len(H0) == 71
    # Homogenize the remaining factor and swap coordinates 2,3 then 1,2.
    assert all(not any(k[2:]) for k, v in H0.terms())
    H23 = sum(v * a ** k[0] * b ** (17 - sum(k)) for k, v in H0.terms())
    H12 = H0.compose(b, a, c, x, y, z)
    R = H0.resultant(H23, 0).gcd(H0.resultant(H12, 0))
    assert (
        R
        and R / (b**49 * (b - 1) ** 36)
        and (R / (b**49 * (b - 1) ** 36)).is_constant()
    )
    print(
        "Three active: signed positive-form identity verified,",
        len(s.terms),
        "multipliers.",
    )
    print(
        "Residual has 71 terms. Resultant gcd up to a nonzero constant: b^49 (b-1)^36."
    )

    return H0, s.terms


if __name__ == "__main__":
    axis()
    plane()
    all_three()
    print("All cases passed.")
