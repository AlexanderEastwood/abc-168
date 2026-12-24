"""Finite checks for coherent basis encoding. Python 3.9+, standard library."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb


def powerset(seq):
    seq = tuple(seq)
    for j in range(len(seq) + 1):
        yield from combinations(seq, j)


def distances(n, edges, directed=False):
    # Record paths by (sending station, edge number) at every hop.
    inf = 10**6
    d = [[0 if a == b else inf for b in range(n)] for a in range(n)]
    path = [[() for _ in range(n)] for _ in range(n)]
    for e, (a, b) in enumerate(edges):
        for v, w in ((a, b), (b, a)):
            d[v][w] = 1 + (e + 3*v + 2*w) % 4 if directed else 1
            path[v][w] = ((v, e),)
    for k, v, w in product(range(n), repeat=3):
        delay = d[v][k] + d[k][w]
        if delay < d[v][w]:
            d[v][w] = delay
            path[v][w] = path[v][k] + path[k][w]
    return (d, path) if max(d[0]) < inf else (None, None)


def cover(d, edges, o, t):
    remote = [v for v in range(len(d)) if d[o][v] > t]
    pasts = [{i for i, ends in enumerate(edges)
              if min(d[u][v] for u in ends) <= t} for v in remote]
    hits = next(z for z in powerset(range(len(edges)))
                if all(a.intersection(z) for a in pasts))
    pack = max(len(z) for z in powerset(pasts)
               if all(a.isdisjoint(b) for a, b in combinations(z, 2)))
    assert pack <= len(hits)
    if len(edges) == len(d)-1:
        assert pack == len(hits)
    assert (not hits) == (t >= max(d[o]))
    return hits


def graph_checks():
    cases = charges = 0
    for n in range(2, 6):
        vertices = range(n)
        all_edges = tuple(combinations(vertices, 2))
        options = (powerset(all_edges) if n < 5 else combinations(all_edges, n-1))
        for edges in options:
            d, paths = distances(n, edges)
            if d is None:
                continue
            if len(edges) == n-1:
                deg = [sum(i in e for e in edges) for i in vertices]
                for o in vertices:
                    children = [0]*n
                    for v in vertices:
                        if v != o:
                            children[paths[o][v][-1][0]] += 1
                    for group in powerset(vertices):
                        assert sum(children[i] for i in group) == (
                            sum(deg[i]-1 for i in group) + int(o in group))
                        charges += 1
            for directed in (False, True):
                d, _ = distances(n, edges, directed)
                for o in vertices:
                    for t in sorted(set(z for row in d for z in row)):
                        cover(d, edges, o, t)
                        cases += 1
    print("Graph, origin and deadline cases:", cases)
    print("Rooted tree group price identities:", charges)


def branches(n, edges, o, t, r, directed=False):
    """Enumerate coherent terms, using differences available by the deadline."""
    d, paths = distances(n, edges, directed)
    hits = cover(d, edges, o, t)
    rows = [[e for e, link in enumerate(edges) if v in link] for v in range(n)]
    rows[o].insert(0, len(edges))  # final coordinate is the unknown input
    routes = []
    for v in range(n):
        if d[o][v] <= t:
            u, source = o, len(edges)
        else:
            _, u, source = min((d[u][v], u, e) for e in hits for u in edges[e])
        assert d[u][v] <= t
        route = [(u, source)] + [(w, e) for (z, e), w in zip(
            paths[u][v], [s for s, _ in paths[u][v][1:]] + [v])]
        assert all(d[a][v] <= t for a, _ in route)
        routes.append(route)
    groups = defaultdict(list)
    for x in product(range(r), repeat=1+len(edges)):
        diff = tuple(tuple((x[e]-x[row[0]]) % r for e in row) for row in rows)
        outputs = []
        for v, route in enumerate(routes):
            previous = rows[v][0]
            shift = 0
            for station, edge in reversed(route):
                row = rows[station]
                shift += diff[station][row.index(edge)] - diff[station][row.index(previous)]
                previous = edge
            outputs.append((x[rows[v][0]]+shift) % r)
        match = all(x[e] == x[-1] for e in hits)
        assert match == all(y == x[-1] for y in outputs)
        groups[diff].append((x[-1], match))
    good = 0
    for terms in groups.values():
        # A record specifies one equal-amplitude term per input label.
        assert sorted(v for v, _ in terms) == list(range(r))
        assert len({ok for _, ok in terms}) == 1
        good += terms[0][1]
    assert len(groups) == r**len(edges)
    assert good * r**len(hits) == len(groups)
    return len(hits), len(groups)


def channel_checks():
    count = 0
    for q in range(2, 10):
        for r in range(1, q+1):
            # Normalize the average subset projection, including off-diagonals.
            matrix = [[0]*q for _ in range(q)]
            for subset in combinations(range(q), r):
                for i, j in product(subset, repeat=2):
                    matrix[i][j] += 1
            kept = comb(q-1, r-1)
            z = F(r-1, q-1)
            for i, j in product(range(q), repeat=2):
                assert F(matrix[i][j], kept) == (1 if i == j else z)
            assert z+(1-z)/q == F(r, q)  # identity weight among phase rotations
            for m in range(7):
                p = F(kept, comb(q, r)*r**m)
                g = F(sum(map(sum, matrix)), q*q*comb(q, r)*r**m)
                assert p == F(r, q*r**m) and g == p*F(r, q)
                assert (q*g/p-1)/(q-1) == z
                if m == 2 and q == 8 and r == 4:
                    assert p == F(1, 32) and z == F(3, 7)
                count += 1
    print("Subset-channel success, overlap and phase-mixture checks:", count)


def chord_checks():
    tested = 0
    for q, m in product(range(2, 7), range(2, 7)):
        points = [(F(0), F(0))] + [
            (F(r, q*r**m), F(r*r, q*q*r**m)) for r in range(q, 0, -1)
        ] + [(F(1), F(1, q*q))]
        lines = []
        for (x, y), (u, v) in zip(points, points[1:]):
            slope = (v-y)/(u-x)
            offset = y-slope*x
            assert slope >= 0 and all(b <= slope*a+offset for a, b in points)
            lines.append((slope, offset))
        for z in combinations_with_replacement(range(5), q):
            if not any(z):
                continue
            # y_i proportional to z_i^2 makes all the powers rational.
            norm = sum(a*a for a in z)**m
            p = F(sum(a**(2*m) for a in z), q*norm)
            g = F(sum(a**m for a in z)**2, q*q*norm)
            assert all(g <= slope*p+offset for slope, offset in lines)
            tested += 1
    print("Rational chord tests:", tested)


def noisy_readout():
    """Interpolate adjacent subset sizes and add accepted wrong-readout runs."""
    count = 0
    for q, m in product(range(2, 10), range(2, 6)):
        for r in range(1, q):
            for a in (F(0), F(1, 3), F(1, 2), F(1)):
                z = g = joint = 0
                for size, w in ((r, a), (r+1, 1-a)):
                    mass = w*F(size, q*size**m)
                    z += mass
                    g += mass*F(size, q)
                    joint += mass*F(size-1, q-1)
                for p in (z, F(1, q), F(1)):
                    admit = (p-z)/(1-z)
                    assert 0 <= admit <= 1 and z+(1-z)*admit == p
                    assert 0 <= joint/p <= z/p <= 1
                    assert joint/p == (q*g-z)/(p*(q-1))
                    count += 1
    # Tick one, Q = 8, 90% correct and 1/8 acceptance.
    p = F(1, 8)
    z = F(9, 10)*p
    assert F(1, 64) <= z <= p
    assert (8*F(1, 64)-z)/(7*p) == F(1, 70)
    print("Mixtures with wrong-readout runs admitted:", count)


def visibility_checks():
    # An origin connects by a two-tick link to a unit-delay five-cycle.
    # Each two remote pasts meet, but their total intersection is empty.
    edges = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 1))
    d, _ = distances(6, edges)
    for v in range(1, 6):
        d[0][v] += 1
        d[v][0] += 1
    assert len(cover(d, edges, 0, 1)) == 2
    pasts = [{i for i, e in enumerate(edges) if any(d[u][v] <= 1 for u in e)}
             for v in range(1, 6)]
    assert all(a & b for a, b in combinations(pasts, 2))
    assert not set.intersection(*pasts)
    rho = max(F(sum(e in s for s in pasts), 5) for e in range(len(edges)))
    assert rho == F(4, 5)

    # Random-subset protocols on the ring, all basis records correct on success.
    # Use coherent labels on two covering edges and their two disjoint sets
    # of assigned outputs. At a fixed seed, unanimity at j costs 1/r^2.
    count = 0
    for q in range(2, 10):
        for r in range(1, q+1):
            p = F(1, q*r)
            absolute = F(r-1, q-1)
            assert (p*absolute)**2 * q*(q-1)*(1-rho) <= 1-q*p
            assert (absolute == 0) == (p == F(1, q))
            count += 1
    print("Slow link to five-cycle: all remote pairs overlap, no common edge.")
    print("Ring basis-perfect visibility bounds checked:", count)


def path_checks():
    count = 0
    for n in range(2, 46):
        for s in range(1, n+1):
            m = (n+s-1)//(2*s)
            # Greedy earliest uncovered remote site, covering as far right as possible.
            x, used = s, 0
            while x < n:
                e = min(n-2, x+s-1)
                assert e-(s-1) <= x <= e+s
                x = e+s+1
                used += 1
            assert m == used
            if n < 1+2*m:
                assert m == n//2
            else:
                lengths = [1]+[2]*m
                extra = n-sum(lengths)
                for i, cap in enumerate([s]+[2*s]*m):
                    add = min(extra, cap-lengths[i])
                    lengths[i] += add
                    extra -= add
                assert extra == 0
                assert lengths[0]-1+sum(v-2 for v in lengths[1:]) == n-1-2*m
            count += 1
    line = tuple((i, i+1) for i in range(6))
    star = tuple((0, i+1) for i in range(6))
    cycle = line[:4]+((4, 0),)
    values, records = [], 0
    for t in range(7):
        m, cases = branches(7, line, 0, t, 3)
        values.append(m)
        records += cases
        for args in [(7, star, 1), (5, cycle, 2), (7, line, 3)]:
            records += branches(*args, t, 2, True)[1]
    assert values == [3, 2, 1, 1, 1, 1, 0]
    print("Path deadline schedules:", count)
    print("Difference records in explicit channel simulations:", records)
    print("Seven sites, endpoint input, Q = 8. Exact success denominators:",
          [8**m for m in values])
    print("Best unconditional overlap denominators:", [8**min(2, m) for m in values])


if __name__ == "__main__":
    graph_checks()
    channel_checks()
    chord_checks()
    noisy_readout()
    visibility_checks()
    path_checks()
