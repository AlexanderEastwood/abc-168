#!/usr/bin/env python3
"""Exact certificates for orbit49.md. Run without -O. No dependencies."""
from functools import lru_cache
from itertools import product
from math import gcd, isqrt
import sys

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


def shear(labels, targets, root, prime=None, speed=False):
    """Coefficient of tau^2 Z with signed inputs i*t_j and optional mu.

    Series use multiindices in t_j. Every coefficient implicitly carries
    tau^W. Build an evaluation graph, then solve its ODEs by total degree.
    """
    zero = (0,) * (len(labels) + int(speed))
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
    mu = Jet({(0,)*len(labels)+(1,): 1}) if speed else Jet()
    momentum = [
        (h, (h*h - wc*wc)*fourth + (a*a - b*b + mu)*half + w*(Y*a - X*b)),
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
            if speed:
                W += 2*n[-1]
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


@lru_cache(None)
def grid(target):
    """Storage order and convolution pairs in the coefficient box."""
    indices = list(product(*(range(a+1) for a in target)))
    positions = {n:i for i, n in enumerate(indices)}
    grid = []
    for l, n in enumerate(indices):
        pairs = tuple((positions[i], positions[j]) for i, j in splits(n))
        prev = tuple(positions[n[:j]+(v-1,)+n[j+1:]] if v else None
                     for j, v in enumerate(n))
        grid.append((n, pairs, prev))
    return grid


def reduced(labels, target, root, p):
    """Fast modular instance of the same recurrence.

    V_j = E_j U^(q_j-2), S_j = U V_j. Thus f_j and f_{ju} are shifts
    of S_j and (q_j-1)V_j. Differentiate V_j by the product rule.
    A speed variable, if present, is last and has weight two.
    """
    assert all(q*q - 2*m*m == 1 for q, m in labels)
    assert len(target) - len(labels) in (0, 1) and sum(target) < p
    nodes = grid(target)
    count = len(nodes)
    data = [(q % p, m*root % p) for q, m in labels]
    inv2 = (p+1)//2
    inv4 = inv2**2 % p
    speed = len(target) > len(labels)

    def vec(start=0):
        return [start]+[0]*(count-1)

    U, w, rot, ww = [vec(1) for _ in range(4)]
    h, a, b, c, X, Y, Xu, Yu, H, Hu = [vec() for _ in range(10)]
    wc, wh, v, xy, wwc = [vec() for _ in range(5)]
    G, V, WG, V_WG, power, out, result = [vec() for _ in range(7)]
    Q = [(vec(1), vec(1), vec()) for _ in labels]
    for l, (n, pairs, prev) in enumerate(nodes):
        if not l:
            continue

        def mul(x, y):
            return sum(x[i]*y[j] for i, j in pairs) % p

        mu = int(speed and sum(n) == 1 and n[-1])
        W = sum(d*q for d, (q, k) in zip(n, data)) + (2*n[-1] if speed else 0)
        dm, dz, dp = (pow(W+r, -1, p) for r in (-1, 0, 1))
        for t, ((q, k), (f, g, _)) in enumerate(zip(data, Q)):
            i = prev[t]
            if i is not None:
                val, deriv = g[i], (q-1)*f[i] % p
                c[l] += val
                X[l] += val*q
                Y[l] += val*k
                Xu[l] += deriv*q
                Yu[l] += deriv*k
                H[l] += val*(q-k)**2
                Hu[l] += deriv*(q-k)**2
        for arr in (c, X, Y, Xu, Yu, H, Hu):
            arr[l] %= p
        wc[l] = mul(w, c)
        wwc[l] = mul(w, wc)
        xy[l] = (mul(Y, a)-mul(X, b)) % p
        h[l] = dm*((mul(h, h)-mul(wc, wc))*inv4 +
                   (mul(a, a)-mul(b, b)+mu)*inv2 + mul(w, xy)) % p
        wh[l] = mul(w, h)
        a[l] = -dm*(mul(ww, Yu)+inv2*(mul(wh, Y)+mul(wwc, X))+mul(wc, b)) % p
        b[l] = -dm*(mul(ww, Xu)+inv2*(mul(wh, X)+mul(wwc, Y))+mul(wc, a)) % p
        w[l] = dz*wh[l]*inv2 % p
        U[l] = w[l]*dp % p
        rot[l] = -mul(wc, rot)*dz % p
        ww[l] = mul(w, w)
        # v = w/U - 1, obtained by v*U = w-U.
        v[l] = (w[l]-U[l]-mul(v, U)) % p
        for (q, k), (f, g, e) in zip(data, Q):
            e[l] = (q*a[l]-k*b[l]+(q-2)*v[l]) % p
            f[l] = dz*mul(f, e) % p
            g[l] = mul(f, U)
        G[l] = (X[l]-Y[l]) % p
        V[l] = (a[l]-b[l]) % p
        WG[l] = mul(w, G)
        V_WG[l] = (V[l]-WG[l]) % p
        power[l] = (mul(G, G)+mul(c, H)) % p
        out[l] = ((mul(ww, power)+mul(V_WG, V_WG)-mul(wh, H))*inv4
                  -(mul(ww, Hu)+mul(WG, V))*inv2) % p
        result[l] = mul(rot, out)

    values = {n: result[l] for l, (n, _, _) in enumerate(nodes)}
    if "--cross-check" in sys.argv:
        direct = shear(labels, [target], root, p, speed=speed)
        assert all(direct[key] == values[key] for key in values)
    return values


def determinant(terms, p=P, r=ROOT):
    """List of (mode index, signed number of copies)."""
    labels = [(ladder[j][0], ladder[j][1]*(1 if n > 0 else -1))
              for j, n in terms if n]
    t = tuple(abs(n) for j, n in terms if n)
    assert sum(t) < p
    a, b = (reduced(labels, t, s*r, p)[t] for s in (1, -1))
    det = (a*a - b*b) % p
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


P2 = 471978251263
ROOT2 = 471823795403


def charge(i):
    return ladder[i][1] // 2 % 49


def balance(j, value):
    possible = [d for d in range(-3, 4) if (charge(j)*d + value) % 49 == 0]
    assert len(possible) == 1
    return possible[0]


def extra_products():
    for j in range(3, 21, 3):
        for i in range(1, 21):
            if i % 3 == 0:
                d = balance(j, charge(i))
                if abs(d) > 1:
                    yield ((j, d), (i, 1))
                continue
            yield ((j, balance(j, 7*charge(i))), (i, 7))
            # Unordered pairs suffice up to conjugation. Matching
            # classes and zero balancing exponents give quadratics.
            for k in range(i+1, 21):
                if k % 3 == 0:
                    continue
                s = 1 if i % 3 != k % 3 else -1
                d = balance(j, s*charge(i) + charge(k))
                if d:
                    yield ((j, d), (i, s), (k, 1))


def speed_column(terms):
    labels = [ladder[j] for j, d in terms]
    t = tuple(d for j, d in terms)
    assert 1 + sum(t) < P2
    a, b = (reduced(labels, t+(1,), s*ROOT2, P2) for s in (1, -1))
    return [(a[t+(u,)], b[t+(u,)]) for u in (0, 1)]


def order_seven():
    assert all(P2 % d for d in range(2, isqrt(P2)+1))
    assert ROOT2**2 % P2 == 2
    for _ in range(42):
        q, m = ladder[-1]
        ladder.append((3*q+4*m, 2*q+3*m))
    assert [j for j, (q, m) in enumerate(ladder)
            if (q % P2, m % P2) == (1, 0)] == [0, 63]
    assert all(charge(i) % 7 == (0, 1, 6)[i % 3] for i in range(21))
    first = second = 0
    for terms in extra_products():
        try:
            determinant(terms)
        except ValueError:  # Nonunit divisor at P. Check every lift modulo 63.
            for lifts in product(range(3), repeat=len(terms)):
                lifted = tuple((i + 21*b, d) for (i, d), b in zip(terms, lifts))
                determinant(lifted, P2, ROOT2)
                second += 1
        else:
            first += 1
    assert (first, second) == (576, 756)
    print("Order-seven anchor, modular checks at", P, first, "and", P2, second)
    for j in range(3, 21, 3):
        e = balance(j, 7*charge(j+1))
        f = balance(j, charge(j+1) + charge(j+2))
        print("anchor class", j, "exponents", e, f)
        assert abs(f) <= abs(e) + 1
        if abs(f) != abs(e) + 1:
            continue
        assert f == e + 1 and e > 0
        for i in range(j, 63, 21):
            col1 = speed_column(((i, e), (i+1, 7)))
            col2 = speed_column(((i, f), (i+1, 1), (i+2, 1)))
            dets = []
            for s in (1, -1):
                a, b = [x+s*y for x, y in col1]
                c, d = [x+s*y for x, y in col2]
                dets.append((a*d - b*c) % P2)
            assert all(dets)
            print("  class", i, "mod 63, speed determinants", *dets)


# Endpoint values for 1000*Q/q. A cost is affine in Q/q.
BOUND = (5828, 5829)


def cost(n):
    a, b, c = n
    return tuple((abs(a)-abs(c))*1000+(abs(b)+6*abs(c))*z for z in BOUND)


def compare(u, v):
    """Verify a strict order throughout the interval with a time gap >2."""
    return all((y-x)*577 > 2000 for x, y in zip(u, v))


def det2(x, y):
    return x[0]*y[1]-x[1]*y[0]


def known(net, first, w):
    a, b, c = net
    if c:
        if w is None:
            return False
        a -= w[0]
        b -= w[1]
    if not a and not b:
        return True
    if first is None:
        return False
    x, y = first
    k = a//x if x else b//y
    return (a, b) == (k*x, k*y)


def categories(i):
    """Prove the product list for an occupied next coefficient."""
    r = charge(i+1)*pow(charge(i), -1, 49) % 49
    nets = []
    for a, b, c in product(range(-49, 50), range(-8, 9), range(2)):
        if (c, b, a) <= (0, 0, 0) or (a+b*r+c*(6*r-1))%49:
            continue
        n = (a, b, c)
        W = cost(n)
        if W[0] <= 49000:
            assert W[1] <= 49000
            nets.append((W, n))
    nets.sort()
    # Before the squared magnitude of v only its linear/uv term is possible.
    mag = cost((0, 2, 0))
    if i != 20:
        assert all(compare(W, mag) or compare(mag, W) for W, n in nets)
        assert [n for W, n in nets if W<mag] == ([(1, 1, 0)] if i == 10 else [])
    first = second = w = None
    products, tied = [], None
    for W in sorted(set(W for W, n in nets)):
        if second is not None:
            break
        if first is not None:
            assert compare(last, W)
        last = W
        options = [n for weight, n in nets if weight == W and not known(n, first, w)]
        if not options:
            continue
        if len(options) == 1:
            products.append(options[0])
        else:
            assert len(options) == 2
            assert first and i in (1, 11)
            assert all(min(n) >= 0 for n in options)
            assert abs(sum(options[0])-sum(options[1])) == 4
            tied = tuple(options)
        for a, b, c in options:
            if c:
                assert w is None
                w = (a, b, c)
            elif first is None:
                first = (a, b)
            else:
                assert second is None
                second = (a, b)
                assert abs(det2(first, second)) == 49
        if tied:
            assert second is not None and max(W) < 48000
            for a, b, c in product(range(-49, 50), range(-8, 9), range(2)):
                if (c, b, a) <= (0, 0, 0) or (a+b*r+c*(6*r-1))%49:
                    continue
                other = cost((a, b, c))
                assert other == W or compare(other, W) or compare(W, other)
    assert second
    assert (tied is not None) == (i in (1, 11))
    print("unit", i, "r", r, "basis", first, second, "single", products, "tie", tied)
    return products, tied


def cheap(i, j, occupied):
    """Least-cost signed complement for every nonzero later charge."""
    r = charge(i+1)*pow(charge(i), -1, 49)%49
    h = charge(j)*pow(charge(i), -1, 49)%49
    candidates = [(cost((a, b, 0)), a, b) for a, b in
                  product(range(-24, 25), range(-4, 5) if occupied else [0])
                  if (a+b*r+h)%49 == 0]
    candidates.sort()
    W, a, b = candidates[0]
    assert max(W) <= 24000
    assert all(compare(W, other) for other, x, y in candidates[1:])
    return ((i, a), (i+1, b), (j, 1))


def extra_check(terms):
    terms = tuple((i, n) for i, n in terms if n)
    assert sum(charge(i)*n for i, n in terms) % 49 == 0
    if len(terms) == 1:
        i, n = terms[0]
        assert abs(n) == 49//gcd(49, charge(i))
        return (0, 0, 1)
    if sum(abs(n) for _, n in terms) == 2:
        return (0, 0, 1)
    try:
        determinant(terms)
    except ValueError:
        for lifts in product(range(3), repeat=len(terms)):
            lifted = tuple((i%21+21*b, d) for (i, d), b in zip(terms, lifts))
            determinant(lifted, P2, ROOT2)
        return (0, 3**len(terms), 0)
    return (1, 0, 0)


def units():
    counts = []
    for i in range(1, 21):
        if i%3 == 0:
            continue
        prod, tie = categories(i)
        for n in prod:
            counts.append(extra_check(tuple((i+d, x) for d, x in enumerate(n))))
        if tie:
            for start in range(i, 63, 21):
                cols = [speed_column(tuple((start+d, x) for d, x in enumerate(n) if x)) for n in tie]
                dets = []
                for sign in (1, -1):
                    col1, col2 = [[a+sign*b for a, b in col] for col in cols]
                    dets.append(det2(col1, col2)%P2)
                assert all(dets)
                print("  class", start, "mod 63, speed determinants", *dets)
        for occupied in (False, True):
            for j in range(1, 21):
                counts.append(extra_check(cheap(i, j, occupied)))
        # With v absent, the first term in w never ties the pure 49th power.
        a = cheap(i, i+2, False)[0][1]
        W = cost((a, 0, 1))
        assert compare(W, (49000, 49000)) or compare((49000, 49000), W)
    assert tuple(sum(t) for t in zip(*counts)) == (430, 981, 87)
    print("Unit products at", P, "and", P2, "and analytic:",
          *(sum(t) for t in zip(*counts)))


def prefixes():
    assert 2828**2*577**2 < 8*1000**2*(577**2-1)
    assert 8*1000**2 < 2829**2
    maxweight = 0
    orders = []
    for j, (q, m) in enumerate(ladder[1:], 1):
        d = 49//gcd(49, charge(j))
        assert (d == 49) == (j % 3 != 0)
        maxweight = max(maxweight, d*q)
        k = j if j % 3 else j-1
        assert maxweight == 49*ladder[k][0] and maxweight > 8*q
        orders.append(maxweight-2)
    assert orders[:6] == [145, 831, 831, 28271, 164785, 164785]
    print("First six sharp Taylor orders:", *orders[:6])


if __name__ == "__main__":
    early()
    collision()
    tail()
    order_seven()
    units()
    prefixes()
