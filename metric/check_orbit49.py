#!/usr/bin/env python3
"""Exact certificates for orbit49.md. Run without -O. No dependencies."""
from functools import lru_cache
from itertools import product
from math import isqrt

if not __debug__:
    raise RuntimeError("Use ordinary Python so the checks run.")

P = 4663
ROOT = 676
SCALE = 1 << 280


class Box:
    """Outward-rounded interval with endpoints in units of 1/SCALE."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        if isinstance(other, int):
            return Box(self.lo + SCALE * other, self.hi + SCALE * other)
        return Box(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            if other < 0:
                return -self * (-other)
            return Box(self.lo * other, self.hi * other)
        vals = (self.lo * other.lo, self.lo * other.hi,
                self.hi * other.lo, self.hi * other.hi)
        return Box(min(vals) // SCALE, -(-max(vals) // SCALE))

    __rmul__ = __mul__

    def __pow__(self, power):
        assert power == 2
        return self * self

    def __truediv__(self, n):
        assert isinstance(n, int) and n > 0
        return Box(self.lo // n, -(-self.hi // n))


@lru_cache(None)
def splits(n):
    return tuple((a, tuple(i-j for i, j in zip(n, a)))
                 for a in product(*(range(i+1) for i in n)))


def shear(labels, targets, root, prime=None):
    """Coefficient of tau^2 Z with signed inputs i*t_j at mu=0.

    Series use multiindices in t_j. Every coefficient implicitly carries
    tau^W. Build an evaluation graph, then solve its ODEs by total degree.
    """
    zero = (0,) * len(labels)
    ops = []

    def divide(a, b):
        if prime:
            return a * pow(b, -1, prime) % prime
        return (a + Box(0, 0)) / b

    class Jet(dict):
        def __missing__(self, key):
            return 0

        def __add__(self, b):
            result = Jet()
            ops.append((result, lambda n: self[n] + b[n]))
            return result

        def __mul__(self, b):
            result = Jet()
            if isinstance(b, Jet):
                ops.append((result, lambda n: sum(self[i] * b[j]
                                                  for i, j in splits(n))))
            else:
                ops.append((result, lambda n: self[n] * b))
            return result

        def __neg__(self):
            return self * (-1)

        def __sub__(self, b):
            return self + (-b)

        def __pow__(self, k):
            assert k >= 0
            if k < 2:
                return self if k else Jet({zero: 1})
            sq = (self * self) ** (k // 2)
            return self * sq if k % 2 else sq

        def shift(self, i):
            result = Jet()
            ops.append((result, lambda n:
                        self[n[:i] + (n[i]-1,) + n[i+1:]] if n[i] else 0))
            return result

    half, fourth = divide(1, 2), divide(1, 4)
    U, w, rot = (Jet({zero: 1}) for _ in range(3))
    h, a, b, c, X, Y, Xu, Yu, H, Hu = (Jet() for _ in range(10))
    angular = []
    for i, (q, m) in enumerate(labels):
        assert q*q - 2*m*m == 1
        k = m * root
        E = Jet({zero: 1})
        angular.append((E, E * (a*q - b*k)))
        f = (E * U**((q-1) % prime if prime else q-1)).shift(i)
        fu = (E * U**((q-2) % prime if prime else q-2)).shift(i) * (q-1)
        c, X, Y = c + f, X + f*q, Y + f*k
        Xu, Yu = Xu + fu*q, Yu + fu*k
        H, Hu = H + f*(q-k)**2, Hu + fu*(q-k)**2

    ww, wc, wh = w*w, w*c, w*h
    momentum = [
        (h, (h*h - wc*wc)*fourth + (a*a - b*b)*half + w*(Y*a - X*b)),
        (a, -ww*Yu - wh*Y*half - wc*w*X*half - wc*b),
        (b, -ww*Xu - wh*X*half - wc*w*Y*half - wc*a),
    ]
    motion = angular + [(w, wh*half), (rot, -wc*rot)]
    G, V = X-Y, a-b
    result = rot * (-(ww*Hu + wh*H*half)*half + ww*(G*G + c*H)*fourth
                    + (V - w*G)**2*fourth - w*G*V*half)

    def evaluate(n):
        for series, rule in ops:
            series[n] = rule(n) % prime if prime else rule(n)

    indices = {n for t in targets for n, _ in splits(t)}
    for n in sorted(indices, key=sum):
        if n != zero:
            W = sum(d*q for d, (q, m) in zip(n, labels))
            evaluate(n)
            for var, rhs in momentum:
                var[n] = divide(rhs[n], W-1)
            evaluate(n)
            for var, rhs in motion:
                var[n] = divide(rhs[n], W)
            U[n] = divide(w[n], W+1)
        evaluate(n)
    return result


ladder = [(1, 0)]
for _ in range(21):
    q, m = ladder[-1]
    ladder.append((3*q + 4*m, 2*q + 3*m))


def determinant(terms):
    """List of (mode index, signed number of copies)."""
    labels = [(ladder[j][0], ladder[j][1]*(1 if n > 0 else -1))
              for j, n in terms if n]
    t = tuple(abs(n) for j, n in terms if n)
    assert sum(t) < P
    a, b = (shear(labels, [t], s*ROOT, P)[t] for s in (1, -1))
    det = (a*a - b*b) % P
    assert det
    return det


def nets(indices, limit):
    """All surviving net exponents up to limit, one per conjugate pair."""
    result = set()
    bounds = [limit // ladder[j][0] for j in indices]
    for n in product(*(range(-v, v+1) for v in bounds)):
        if n <= (0,)*len(n):
            continue
        w = sum(abs(a)*ladder[j][0] for a, j in zip(n, indices))
        if w <= limit and sum(a*ladder[j][1] for a, j in zip(n, indices)) % 49 == 0:
            result.add((w, n))
    return result


def collision():
    # Each row gives (target, lower, upper, power) in decimal units.
    # Certify lower*10^power < |larger|-|smaller| and
    # |larger|+|smaller| < upper*10^power by integer arithmetic.
    rows = [
        ((1, 8, 0), 22, 23, -6),
        ((2, 2, 1), 16, 17, 5),
        ((7, 7, 0), 18, 19, -3),
        ((8, 1, 1), 84, 85, 6),
    ]
    r = isqrt(2*SCALE*SCALE)
    out = [shear(ladder[1:4], [t for t, *_ in rows], Box(r, r+1)*s)
           for s in (1, -1)]
    for t, low, high, power in rows:
        a, b = (x[t] for x in out)
        small = max(abs(a.lo), abs(a.hi))
        assert b.lo*b.hi > 0
        gap = min(abs(b.lo), abs(b.hi)) - small
        total = max(abs(b.lo), abs(b.hi)) + small
        num = SCALE * 10**max(0, power)
        den = 10**max(0, -power)
        assert low*num < gap*den <= total*den < high*num
        print(t, "singular values between", low, "and", high, "times 10^", power)
    assert 23*10**11 < 2*16*10**11
    assert 18*10**10 > 2*85*10**9


def early():
    assert nets((1, 2, 3), 140) == {
        (35, (6, -1, 0)), (70, (12, -2, 0)), (105, (18, -3, 0)),
        (140, (24, -4, 0)), (139, (1, 8, 0)), (139, (2, 2, 1)),
        (140, (7, 7, 0)), (140, (8, 1, 1))}
    assert nets((1, 3), 147) == {(141, (14, 1)), (147, (49, 0))}
    assert nets((2, 3), 416) == {(337, (14, -1)), (416, (7, 3))}
    assert nets((2, 4), 833) == {(832, (15, 1)), (833, (49, 0))}
    print("Four net-exponent enumerations passed.")
    for pairs in [((1, 6), (2, -1)), ((1, 14), (3, 1)),
                  ((2, -14), (3, 1)), ((2, 7), (3, 3)), ((2, 15), (4, 1))]:
        print(pairs, "determinant mod", P, "=", determinant(pairs))


def tail():
    assert all(P % d for d in range(2, isqrt(P)+1))
    assert ROOT**2 % P == 2
    for mod in (P, 49):
        assert [j for j, (q, m) in enumerate(ladder)
                if (q % mod, m % mod) == (1, 0)] == [0, 21]
    assert all(m % 49 for q, m in ladder[1:21])
    for bases in [(1,), (1, 2), (2,), (2, 3)]:
        quadratic = certified = worst = 0
        for r in range(1, 21):
            options = []
            for n in product(range(-24, 25), repeat=len(bases)):
                terms = tuple(zip(bases, n))
                if (ladder[r][1] + sum(ladder[j][1]*a for j, a in terms)) % 49:
                    continue
                options.append((sum(ladder[j][0]*abs(a) for j, a in terms), terms))
            options.sort()
            cost, terms = options[0]
            assert len(options) == 1 or cost < options[1][0]
            worst = max(worst, cost)
            if sum(abs(a) for j, a in terms) == 1:
                quadratic += 1
            else:
                determinant(terms + ((r, 1),))
                certified += 1
        assert worst <= (72 if 1 in bases else 408)
        print("bases", bases, "max cost", worst, "quadratic", quadratic,
              "modular", certified, "neutral 1")


if __name__ == "__main__":
    early()
    collision()
    tail()
