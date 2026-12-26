#!/usr/bin/env python3
"""Exact finite audit of Farey map consequences. Standard Python 3.9+.

Run python3 -IB -S impact.py. No data downloads and no spectral input.
A signed integer s encodes the real number sign(s)*sqrt(abs(s)).
Therefore ordinary integer multiplication computes products of roots.
"""
from collections import Counter, deque
from math import gcd, isqrt


def check(p, why):
    if not p:
        raise ArithmeticError(why)


def exact(a, b):
    q, r = divmod(a, b)
    check(r == 0, "nonintegral quotient")
    return q


def primes(n):
    a = []
    for p in range(2, n+1):
        if n % p == 0:
            a.append(p)
            while n % p == 0:
                n //= p
    return a


def canon(x, y, n):
    return min((x % n, y % n), (-x % n, -y % n))


def graph(n):
    """Direct determinant tests for all pairs. No cover formula."""
    vertices = [(a, b) for a in range(n) for b in range(n)
                if gcd(a, b, n) == 1 and (a, b) == canon(a, b, n)]
    rows = [[] for _ in vertices]
    for i, (a, b) in enumerate(vertices):
        for j in range(i):
            c, d = vertices[j]
            if (a*d-b*c) % n in (1, n-1):
                rows[i].append(j)
                rows[j].append(i)
    check(all(len(row) == n for row in rows), "wrong degree")
    # Each primitive v can be completed to a matrix [v,w] of determinant
    # one. Such matrices preserve adjacency and act transitively after
    # sign normalization. This justifies using one diagonal for traces.
    for (a, b), row in zip(vertices, rows):
        c, d = vertices[row[0]]
        if (a*d-b*c) % n != 1:
            c, d = -c, -d
        check((a*d-b*c) % n == 1, "failed to complete primitive column")
    return vertices, rows


def steps(rows, v):
    at = v.__getitem__
    return [sum(map(at, row)) for row in rows]


def square_relation(rows, i):
    """First dependence of e_i,A²e_i,... using fraction-free row operations."""
    n = len(rows)
    v = [0]*n
    v[i] = 1
    pivots = []
    even, odd = [], []
    for k in range(n+1):
        a = v[:]
        coeff = [0]*k + [1]
        for t, b, c in pivots:
            if a[t]:
                x, y = b[t], a[t]
                a = [x*u-y*w for u, w in zip(a, b)]
                coeff = [x*u for u in coeff]
                for j, w in enumerate(c):
                    coeff[j] -= y*w
                g = gcd(*a, *coeff)
                if g != 1:
                    a = [u//g for u in a]
                    coeff = [u//g for u in coeff]
        if not any(a):
            return [exact(x, coeff[-1]) for x in coeff], even, odd
        pivots.append((next(j for j, u in enumerate(a) if u), a, coeff))
        even.append(n*v[i])
        v = steps(rows, v)
        odd.append(n*v[i])
        v = steps(rows, v)
    raise ArithmeticError("no dependence")


def evaluate(poly, x):
    result = 0
    for a in reversed(poly):
        result = result*x + a
    return result


def divide(poly, x):
    coeff = [poly[-1]]
    for a in poly[-2:0:-1]:
        coeff.append(a+x*coeff[-1])
    check(poly[0]+x*coeff[-1] == 0, "bad factor")
    return list(reversed(coeff))


def trace(poly, moments):
    return sum(a*b for a, b in zip(poly, moments))


def spectrum(n, rows, i):
    """Lagrange projection on A², then split signs using odd traces."""
    poly, even, odd = square_relation(rows, i)
    # Verify the polynomial identity afresh by matrix-free Horner evaluation.
    v = [0]*len(rows)
    for c in reversed(poly):
        v = steps(rows, steps(rows, v))
        v[i] += c
    check(not any(v), "residual on cyclic vector")
    sq = [s for s in range(n*n+1) if evaluate(poly, s) == 0]
    check(len(sq) == len(poly)-1, "A² annihilator did not split into distinct integer roots")
    out = Counter()
    for s in sq:
        f = divide(poly, s)
        scale = evaluate(f, s)
        count = exact(trace(f, even), scale)
        diff = exact(trace(f, odd), scale)
        check(count > 0, "spurious eigenspace")
        if not s:
            check(diff == 0, "nonzero signed sum at zero")
            out[0] = count
            continue
        k = isqrt(s)
        if k*k != s:
            check(diff == 0, "unequal irrational conjugates")
        imbalance = exact(diff, k)
        out[s] = exact(count+imbalance, 2)
        out[-s] = exact(count-imbalance, 2)
    check(min(out.values()) >= 0 and sum(out.values()) == len(rows), "bad multiplicities")
    check(out[n*n] == 1 and out[-n*n] == 0, "top root check")
    check(sum(abs(t)*c for t, c in out.items()) == n*len(rows), "second trace")
    return +out


def product(a, b):
    out = Counter()
    for x, cx in a.items():
        for y, cy in b.items():
            out[x*y] += cx*cy
    return out


def prime_prediction(n, specs, ps):
    """Test the prime and prime-power cases in their intended ranges."""
    if n <= 4:
        return {2: Counter({4: 1, -1: 2}), 3: Counter({9: 1, -1: 3}),
                4: Counter({16: 1, -4: 2, 0: 3})}[n]
    p, = ps
    if p == n:
        m = exact((p-3)*(p+1), 4)
        return Counter({n*n: 1, -1: n, n: m, -n: m})
    low = specs[n//p]
    c = (p-1)*sum(low.values())
    out = Counter({p*p*t: mult for t, mult in low.items()})
    out.update({0:c, n:exact(p*c, 2), -n:exact(p*c, 2)})
    return out


def check_two_step(n, vertices, rows, base):
    """Direct common-neighbor counts, checked against the two congruences."""
    src = set(rows[base])
    counts = [len(src.intersection(row)) for row in rows]
    for (b, d), value in zip(vertices, counts):
        r = gcd(d, n)
        expect = r*len({(b+1) % n, (b-1) % n} & set(range(0, n, r)))
        check(value == expect, "two-step count mismatch")
    return len(vertices)*sum(t*t for t in counts)


def pretty(spec):
    return " ".join(f"{k}:{spec[k]}" for k in sorted(spec))


def check_levels():
    specs = {}
    print("Levels 2..50. Spectra use signed square:multiplicity.")
    prime, twice, bad_lemma, ram = [], [], [], []
    print("n V second_squared lemma8.1_squared threshold_squared strict_Ramanujan")
    for n in range(2, 51):
        vertices, rows = graph(n)
        base = vertices.index((1, 0))
        s = specs[n] = spectrum(n, rows, base)
        check(check_two_step(n, vertices, rows, base) == sum(t*t*c for t, c in s.items()),
              "fourth trace mismatch")
        ps = primes(n)
        if len(ps) == 1:
            check(s == prime_prediction(n, specs, ps), f"prime-power spectrum at {n}")
            prime.append(n)
        if n > 2 and n % 4 == 2:
            check(s == product(specs[2], specs[n//2]), f"twice odd at {n}")
            twice.append(n)
        second = max(abs(t) for t in s if t != n*n)
        pred = exact(n*n, {2:4, 3:9}.get(ps[0], ps[0])) if n > 4 else None
        if pred is not None and pred != second:
            bad_lemma.append(n)
        if n % 2 == 0:
            corrected = exact(n*n, 4)
        else:
            corrected = max(exact(n*n, 9 if p == 3 else p) for p in ps)
        check(corrected == second and -corrected in s, f"corrected extremum at {n}")
        limit = 4*(n-1)
        check(second != limit, "boundary equality")
        if n in ps:
            check(second < limit, "prime misses threshold")
        if second < limit and n not in ps:
            ram.append(n)
        if n in (2,3,4,5,6,8,9,10,12,14,15,16,18,20,21,24,25,27,28,30,33,35,36,39,45):
            print(n, len(vertices), second, pred if pred is not None else "-", limit,
                  "yes" if second < limit else "no")
    check(bad_lemma == [15, 21, 45], "unexpected extremal errors")
    check(ram == [4,6,8,9,10,12,14,15,21,27,33], "unexpected composite Ramanujan list")
    print("All levels 2..50 attain the corrected nontrivial modulus at a negative root.")
    print("Two-step congruence counts and direct fourth traces agree throughout.")
    print("Prime or prime-power spectra agree:", *prime)
    print("Twice-odd spectra agree:", *twice)
    print("Lemma 8.1 disagreements:", *bad_lemma)
    print("Composite Ramanujan levels:", *ram)
    return specs


def fourth(s):
    return sum(t*t*c for t, c in s.items())


def mixed(specs):
    bad_mult, bad_full, bad_low = [], [], []
    print("\nSplits in Theorem 1.4(ii) with 2 < l < m and lm <= 50")
    print("n l m |V|/2 product_pmroot total_pmroot sector_pmroot tr4_actual tr4_proposed full_match")
    for n, s in specs.items():
        for l in range(3, isqrt(n)+1):
            m, rem = divmod(n, l)
            if rem or gcd(l, m) > 1 or l % 4 == 2 or m % 4 == 2:
                continue
            unsigned = product(specs[l], specs[m])
            half = exact(sum(s.values()), 2)
            check(sum(unsigned.values()) == half and all(s[x] >= c for x, c in unsigned.items()),
                  "product sector missing")
            odd = s-unsigned
            check(all(odd[t] == odd[-t] for t in odd), "unpaired complement")
            expected = unsigned + Counter({n:exact(half,2), -n:exact(half,2)})
            total, old = s[n]+s[-n], unsigned[n]+unsigned[-n]
            if total != half:
                bad_mult.append(n)
            if total < half:
                bad_low.append(n)
            if expected != s:
                bad_full.append(n)
            print(n,l,m,half,old,total,total-old,fourth(s),fourth(expected),s==expected)
    check(bad_mult[0] == 20 and bad_low[0] == 24 and bad_full[0] == 24, "unexpected first failure")
    print("Total multiplicity differs from half:", *bad_mult)
    print("Combined multiplicity below half:", *bad_low)
    print("Full spectrum differs:", *bad_full)
    for n, l in [(12,3),(15,3),(20,4),(21,3),(24,8),(28,4),(35,5),(36,4),(45,9)]:
        s = specs[n]
        product_sector = product(specs[l], specs[n//l])
        print(f"n={n} actual", pretty(s))
        print(f"n={n} after subtracting product multiplicities", pretty(s-product_sector))


def diameter(n, j):
    """Hecke graph directly from ad-jbc = ±1, using only unit j cases."""
    check(gcd(n, j) == 1, "factor must be a unit")
    vertices, _ = graph(n)
    size = len(vertices)
    rows = [[] for _ in range(2*size)]
    for i, (a, c) in enumerate(vertices):
        for k, (b, d) in enumerate(vertices):
            if (a*d-j*b*c) % n in (1, n-1):
                rows[i].append(k+size)
                rows[k+size].append(i)
    check(all(len(r) == n for r in rows), "Hecke degree mismatch")
    diam = 0
    for start in range(len(rows)):
        distances = [-1]*len(rows)
        distances[start] = 0
        q = deque([start])
        while q:
            x = q.popleft()
            for y in rows[x]:
                if distances[y] < 0:
                    distances[y] = distances[x]+1
                    q.append(y)
        check(-1 not in distances, "disconnected Hecke graph")
        diam = max(diam, max(distances))
    return diam


def small_diameters():
    print("\nHecke graphs in Theorem 9.4 through level 12, level:diameter")
    for j, name in ((2, "M4"), (3, "M6")):
        tested = {n:diameter(n, j) for n in range(2,13) if gcd(n,j)==1}
        check(all(d == (3 if n < 5 else 4) for n, d in tested.items()), "unexpected Hecke diameter")
        print(name, pretty(tested))


if __name__ == "__main__":
    mixed(check_levels())
    small_diameters()
    print("All exact audit checks passed.")
