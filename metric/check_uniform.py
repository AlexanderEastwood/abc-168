"""Check the first-digit obstruction and higher-precision eigenline orbits."""

from fractions import Fraction
from math import gcd
from itertools import product

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def multiply(M, N):
    a, b, c, d = M
    e, f, g, h = N
    return (a*e + b*g, a*f + b*h, c*e + d*g, c*f + d*h)


def matrix(word):
    steps = {"A": (1, 1, 0, 1), "B": (1, 1, 2, 1), "C": (1, 0, 2, 1)}
    M = (1, 0, 0, 1)
    for move in word:
        M = multiply(M, steps[move])
    return M


WORDS = {w: matrix(w) for w in ("BB", "AAC", "ACA", "CAA", "ACC", "CAC", "CCA")}
SCALES = (1, 2, 4)


def move(W, state, modulus):
    # State consists of the scale X up to sign modulo 7 and slope Y/X.
    sigma, t = state
    a, b, c, d = W
    unit = a + b*t
    assert unit % 7 in (2, 4)
    return (sigma*unit % 7, (c + d*t)*pow(unit, -1, modulus) % modulus)


def centers(delta):
    result = {}
    for name, W in WORDS.items():
        a, b, c, d = W
        if (c + (d-a)*delta - b*delta**2) % 7:
            continue
        mu = (a + b*delta) % 7
        assert mu in (2, 4)
        f, = [j for j in range(7)
              if move(W, (1, delta + 7*j), 49)[1] == delta + 7*j]
        result[name] = f
        for sigma, j in product(SCALES, range(7)):
            target = delta + 7*((mu*j + (1-mu)*f) % 7)
            assert move(W, (sigma, delta + 7*j), 49) == (mu*sigma % 7, target)
    assert 2 <= len(result) <= 3
    assert len(set(result.values())) == len(result)
    return result


def modular_rank(rows, p=101):
    # A nonzero minor modulo p is also nonzero over the rationals.
    basis = {}
    for row in rows:
        for col, entry in enumerate(row):
            if not entry:
                continue
            if col not in basis:
                inv = pow(entry, -1, p)
                basis[col] = [(x*inv) % p for x in row]
                break
            row[:] = [(x-entry*y) % p for x, y in zip(row, basis[col])]
    return len(basis)


def check_rank(delta, names, r):
    # At fixed base slope, a weighted orbit average is constant on each cycle.
    # Test the actual incidence matrix, independently of the Fourier argument.
    modulus = 7**r
    states = list(product(SCALES, range(delta, modulus, 7)))
    membership = {v: [] for v in states}
    ncols = 0
    for name in names:
        pending = set(states)
        before = ncols
        while pending:
            first = pending.pop()
            v = first
            while True:
                membership[v].append(ncols)
                v = move(WORDS[name], v, modulus)
                if v == first:
                    break
                pending.remove(v)
            ncols += 1
        assert ncols - before == 1 + 6*(r-1)

    def rows():
        for v in states:
            assert len(membership[v]) == len(names)
            row = [0]*ncols
            for j in membership[v]:
                row[j] = 1
            yield row

    # Every word partitions the same states. Column sums for each word
    # agree, giving len(names)-1 independent relations over the rationals.
    rank = modular_rank(rows())
    assert rank == ncols - len(names) + 1
    return rank


def check_minimum(s, r):
    h = r-s
    N = 24*7**(s+r-2)
    if h == 0:
        return N // (3*7**(s-1))
    masses = [Fraction(3, 4)]
    masses += [Fraction(6, 4*7**k) for k in range(1, h)]
    masses += [Fraction(1, 4*7**(h-1))]
    assert sum(masses) == 1
    costs = [mass*N/(3*7**(r-1-k)) for k, mass in enumerate(masses)]
    assert costs == [n*7**(s-1) for n in [6] + [12]*(h-1) + [14]]
    return int(sum(costs))


def admissible(name, n):
    # Necessary only. Any odd prime divisor of D needs an eigenline.
    if any(n % p == 0 for p in (3, 5, 11, 13, 19)):
        return False
    if name == "BB":
        return n % 8 in (2, 6)
    if name.count("A") == 2:
        return n % 16 in (4, 12, 14)
    return n % 8 == 7


def step(W, z):
    a, b, c, d = W
    x, y = z
    return a*x+b*y, c*x+d*y


def signed_index(W, z):
    x, y = z
    u, v = step(W, z)
    return x*v-y*u


def radical_product(z, w):
    # Pairs (X,Y) represent Y+X sqrt(2).
    x, y = z
    u, v = w
    return x*v+y*u, y*v+2*x*u


def bb_seeds(r):
    for k in range(r+1):
        for sign in ((1, -1) if k else (1,)):
            factor = (0, 1)
            for _ in range(k):
                factor = radical_product(factor, (sign, 3))
            roots = [(0, 1)] if k == r else [(0, 1), (2, 5), (1, 5)]
            for alpha in roots:
                for unit in ([(0, 1)] if k == r else [(0, 1), (1, 1)]):
                    z = radical_product(factor, radical_product(alpha, unit))
                    while min(z) <= 0:
                        z = step(WORDS["BB"], z)
                    yield z


def base(z):
    x, y = z
    return min((x % 7, y % 7), (-x % 7, -y % 7))


def label(z, r):
    x, y = z
    if x % 7:
        return base(z), y*pow(x, -1, 7**r) % 7**r
    return base(z), x*pow(y, -1, 7**r) % 7**r


def cycle(name, z, r=1):
    W = WORDS[name]
    seen = set()
    while label(z, r) not in seen:
        seen.add(label(z, r))
        z = tuple(v % 7**r for v in step(W, z))
    return frozenset(seen if r > 1 else [v for v, t in seen])


def check_bb(r):
    W = WORDS["BB"]
    seen = set()
    seeds = list(bb_seeds(r))
    assert len(seeds) == 8+12*(r-1)
    assert max(abs(signed_index(W, z)) for z in seeds) == 46*7**(r-1)
    for x, y in seeds:
        assert min(x, y) > 0 and y % 2 and gcd(x, y) == 1
        labels = cycle("BB", (x, y), r)
        assert seen.isdisjoint(labels)
        seen.update(labels)
    assert len(seen) == 24*7**(r-1)


def check_mixed(r):
    N = 24*7**(r-1)
    W = WORDS["BB"]
    points = set()
    for z in bb_seeds(r):
        if signed_index(W, z) % 7 == 0:
            points.update(cycle("BB", z, r))
    assert len(points) == N//4
    for name, pairs, costs in [
            ("AAC", [(3, 1), (2, 3), (1, 5)], [4, 34, 68]),
            ("ACC", [(1, 1), (5, 3), (4, 1)], [1, 31, 47])]:
        for z, cap in zip(pairs, costs):
            assert z[1] % 2 and gcd(*z) == 1
            assert abs(signed_index(WORDS[name], z)) == cap <= 46*7**(r-1)
            visited = cycle(name, z, r)
            assert len(visited) == N//8 and not (visited & points)
            points.update(visited)
    assert len(points) == N


def candidates(cap):
    # Superset of attainable base cycles. No bound on seed coordinates.
    pool = set()
    for name, W in WORDS.items():
        residues = {n % 7 for n in range(-cap, cap+1) if admissible(name, n)}
        for z in product(range(7), repeat=2):
            if z != (0, 0) and signed_index(W, z) % 7 in residues:
                pool.add(cycle(name, z))
    return pool


def partition(pool, remaining):
    if not remaining:
        return True
    pivot = min(remaining)
    return any(partition(pool, remaining-o) for o in pool
               if pivot in o and o <= remaining)


def check_base():
    full = {base(z) for z in product(range(7), repeat=2) if z != (0, 0)}
    assert len(set().union(*candidates(16))) == 23
    witnesses = set()
    for name, W in WORDS.items():
        for x, y in product(range(1, 8), range(1, 8, 2)):
            if gcd(x, y) == 1 and abs(signed_index(W, (x, y))) <= 17:
                witnesses.update(cycle(name, (x, y)))
    assert witnesses == full
    score = {(0, 3): -1, (1, 0): -1, (3, 2): -1, (3, 5): -1,
             (1, 3): 1, (1, 4): 1}
    assert sum(score.values()) < 0
    assert all(sum(score.get(z, 0) for z in o) >= 0 for o in candidates(40))
    assert not partition(candidates(45), full)
    # (word, X, Y, numerator of probability with denominator 96)
    mixture = [
        ("ACC", 1, 5, 6), ("CCA", 2, 3, 4), ("AAC", 1, 1, 6),
        ("CAC", 2, 1, 4), ("CAC", 1, 7, 12), ("ACC", 2, 1, 6),
        ("AAC", 2, 1, 2), ("ACC", 5, 3, 4), ("AAC", 2, 3, 3),
        ("CCA", 1, 3, 6), ("CAA", 2, 5, 2), ("BB", 2, 3, 5),
        ("CAA", 1, 3, 6), ("ACC", 4, 3, 6), ("CCA", 1, 9, 6),
        ("CAC", 1, 1, 6), ("CAA", 2, 7, 3), ("CAC", 1, 5, 6),
        ("ACA", 4, 3, 3),
    ]
    hits = dict.fromkeys(full, 0)
    for name, x, y, n in mixture:
        assert min(x, y, n) > 0 and y % 2 and gcd(x, y) == 1
        assert abs(signed_index(WORDS[name], (x, y))) <= 41
        for z in cycle(name, (x, y)):
            hits[z] += n
    assert set(hits.values()) == {12}
    assert sum(n for _, _, _, n in mixture) == 96


if __name__ == "__main__":
    for delta in range(1, 7):
        words = centers(delta)
        ranks = [check_rank(delta, words, r) for r in range(2, 5)]
        print("slope", delta, "centers", sorted(words.items()), "ranks", ranks)
    for s in range(1, 5):
        costs = [check_minimum(s, r) for r in range(s, s+5)]
        assert costs == [(8+12*h)*7**(s-1) for h in range(5)]
        print("s", s, "minimum for r-s from 0 to 4", costs)
    for p in (3, 5, 11, 13, 19):
        assert all((x*x-32) % p for x in range(p))
    for name, W in WORDS.items():
        for k in (1, 2):
            for cap in (45, 46):
                residues = {t % 7 for t in range(-cap, cap+1)
                            if admissible(name, 7**k*t)}
                assert (len(residues) == 7) == (name == "BB" and cap == 46)
    check_base()
    for r in range(1, 6):
        check_bb(r)
        if r >= 2:
            check_mixed(r)
    print("PASS uniform mixtures with exactly one quarter BB mass for r=2 through 5")
    print("base caps for coverage, uniformity and partition", 17, 41, 46)
    print("uniform caps at s=1, r=2 to 5", [46*7**k for k in range(1, 5)])
