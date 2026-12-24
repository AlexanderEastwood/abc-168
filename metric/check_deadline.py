"""Finite checks for coherent labels on a tree with positive directed delays.

The basis enumeration models subtraction, measurement of differences and
conditional shifts. Every surviving term in a measurement branch has the
same positive amplitude, so counting terms also checks the coherent state.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product


def labelled_trees(n):
    """Decode all Prüfer words, including the empty word for n=2."""
    for word in product(range(n), repeat=n - 2):
        leaves = set(range(n))
        edges = []
        for i, vertex in enumerate(word):
            leaf = min(leaves.difference(word[i:]))
            leaves.remove(leaf)
            edges.append((leaf, vertex))
        edges.append(tuple(sorted(leaves)))
        yield edges


def tree_data(edges, directed):
    n = len(edges) + 1
    incident = [[] for _ in range(n)]
    travel = {}
    for e, (u, v) in enumerate(edges):
        incident[u].append(e)
        incident[v].append(e)
        travel[u, v] = 1 + (3 * e + u + n) % 4 if directed else 1
        travel[v, u] = 1 + (e + 2 * v + n) % 5 if directed else 1
    # Paths are stored from the receiver back to each possible sender.
    paths = {}
    for v in range(n):
        paths[v, v] = (0, ())
        pending = [v]
        while pending:
            u = pending.pop()
            t, path = paths[v, u]
            for e in incident[u]:
                w = sum(edges[e]) - u
                if (v, w) not in paths:
                    paths[v, w] = (t + travel[w, u], path + ((u, e),))
                    pending.append(w)
    # A route lists local differences needed to obtain the pivot label.
    # Each pair (station, edge) selects the outgoing edge at that station.
    times, routes = {}, {}
    for v in range(n):
        for e, ends in enumerate(edges):
            u = min(ends, key=lambda a: paths[v, a][0])
            t, path = paths[v, u]
            times[v, e] = t
            routes[v, e] = path + ((u, e),)
            assert max(paths[v, w][0] for w, _ in routes[v, e]) == t
    return incident, times, routes, {vu: entry[0] for vu, entry in paths.items()}


def solve(edges, times, distance, deadline):
    """Check the rooted greedy construction against two exhaustive optima."""
    n = len(edges) + 1
    sources = [{e for e in range(n - 1) if times[v, e] <= deadline}
               for v in range(n)]
    best = next(h for k in range(1, n)
                for h in combinations(range(n - 1), k)
                if all(s.intersection(h) for s in sources))
    packed = next(vs for k in range(n, 0, -1)
                  for vs in combinations(range(n), k)
                  if all(sources[u].isdisjoint(sources[v])
                         for u, v in combinations(vs, 2)))
    # Subdivide each edge and root the resulting tree at station zero.
    adj = [[] for _ in range(2 * n - 1)]
    for e, ends in enumerate(edges):
        for u in ends:
            adj[u].append(n + e)
            adj[n + e].append(u)
    depth = {0: 0}
    queue = [0]
    for u in queue:
        for w in adj[u]:
            if w not in depth:
                depth[w] = depth[u] + 1
                queue.append(w)
    expanded = [{n + e for e in s} |
                {u for u in range(n) if distance[v, u] <= deadline}
                for v, s in enumerate(sources)]
    left = set(range(n))
    hits, selected = [], []
    while left:
        tops = {v: min(expanded[v], key=depth.get) for v in left}
        v = max(left, key=lambda i: (depth[tops[i]], i))
        a = tops[v]
        selected.append(v)
        hits.append((a if a >= n else adj[a][0]) - n)
        left = {i for i in left if a not in expanded[i]}
    assert all(s.intersection(hits) for s in sources)
    assert all(sources[u].isdisjoint(sources[v])
               for u, v in combinations(selected, 2))
    assert len(selected) == len(hits) == len(best) == len(packed)
    return tuple(hits)


def branches(incident, routes, times, deadline, pivots, r):
    n = len(incident)
    choices = [min(pivots, key=lambda e: times[v, e]) for v in range(n)]
    assert all(times[v, e] <= deadline for v, e in enumerate(choices))
    groups = defaultdict(list)
    for x in product(range(r), repeat=n - 1):
        differences = tuple(tuple((x[e] - x[row[0]]) % r for e in row)
                            for row in incident)

        def shift(v, pivot):
            answer = 0
            previous = incident[v][0]
            for u, edge in routes[v, pivot]:
                row = incident[u]
                answer += (differences[u][row.index(edge)] -
                           differences[u][row.index(previous)])
                previous = edge
            return answer % r

        result = tuple((x[incident[v][0]] + shift(v, e)) % r
                       for v, e in enumerate(choices))
        assert result == tuple(x[e] for e in choices)
        # Compare using the observer's pooled records only.
        accept = len({shift(0, e) for e in pivots}) == 1
        assert accept == (len({x[e] for e in pivots}) == 1)
        groups[differences].append((accept, result))
    good = 0
    for records in groups.values():
        assert len(records) == r and len({a for a, _ in records}) == 1
        if records[0][0]:
            assert sorted(z for _, z in records) == [(j,) * n for j in range(r)]
            good += 1
    assert good * r ** (len(pivots) - 1) == len(groups)
    return len(groups)


def check_chords(q, k):
    """Exact rational grid including odd k, using y_j proportional to z_j^2."""
    vertices = [(Fraction(0), Fraction(0))]
    for r in range(q, 0, -1):
        vertices.append((Fraction(1, r ** (k - 1)), Fraction(1, r ** (k - 2))))
    lines = []
    for (p, g), (p2, g2) in zip(vertices, vertices[1:]):
        slope = (g2 - g) / (p2 - p)
        intercept = g - slope * p
        assert slope >= 0 and intercept >= 0
        assert all(y <= slope * x + intercept for x, y in vertices)
        lines.append((slope, intercept))
    if (q, k) == (3, 3):
        p = Fraction(1, 2)
        overlap = min(a * p + b for a, b in lines) / (q * p)
        assert overlap == Fraction(4, 9)
    samples = 0
    for z in combinations_with_replacement(range(6), q):
        if not any(z):
            continue
        norm = sum(x ** 2 for x in z) ** k
        prob = Fraction(sum(x ** (2 * k) for x in z), norm)
        bound = Fraction(sum(x ** k for x in z) ** 2, norm)
        curve = min(a * prob + b for a, b in lines)
        assert bound <= curve
        if k >= 3:
            assert (bound == curve) == (len(set(z) - {0}) == 1)
        samples += 1
    return samples


def check_paths():
    """Enumerate all digit-wise cost choices and compare with the converse."""
    count = 0
    for n in range(3, 18):
        alpha = (n + 1) // 2
        for t in range(n // 2 + 1):
            limit = 2 * t + 2
            k = (n + limit - 1) // limit
            digits = [(0, alpha - 1)]
            for j in range(k, n // 2 + 1):
                size, extra = divmod(n, j)
                sizes = [size + (i < extra) for i in range(j)]
                assert all(2 <= s <= limit for s in sizes)
                assert max((s - 1) // 2 for s in sizes) <= t
                digits.append((sum(s - 2 for s in sizes), j - 1))
            choices = {(0, 0)}
            for b in range(1, 7):
                choices = {(c + d, s + e) for c, s in choices for d, e in digits}
                earliest = min(c for c, s in choices if s == (k - 1) * b)
                assert earliest == b * max(0, n - 2 * k)
                for cap in range((n - 2) * b + 1):
                    best = min(s for c, s in choices if c <= cap)
                    lower2 = max(2 * (k - 1) * b, 2 * ((alpha - 1) * b - cap),
                                 (n - 2) * b - cap)
                    assert 0 <= 2 * best - lower2 <= 1
                    count += 1
    return count


def main():
    count = tests = records = 0
    for n in range(2, 6):
        for edges in labelled_trees(n):
            count += 1
            for directed in (False, True):
                incident, times, routes, distance = tree_data(edges, directed)
                radius = min(max(times[v, e] for v in range(n))
                             for e in range(n - 1))
                for t in sorted(set(times.values())):
                    hits = solve(edges, times, distance, t)
                    assert (len(hits) == 1) == (t >= radius)
                    tests += 1
                    for r in (2, 3):
                        records += branches(incident, routes, times, t, hits, r)
    print("Labelled trees on 2 through 5 vertices:", count)
    print("Unit and directed delay cases at edge-cover breakpoints:", tests)
    print("Difference records checked for dimensions 2 and 3:", records)
    samples = sum(check_chords(q, k) for q in range(2, 7) for k in range(2, 9))
    print("Exact rational samples for the finite tradeoff:", samples)
    print("Path budgets checked against the converse:", check_paths())
    for name, edges in [('path', [(u, u + 1) for u in range(6)]),
                        ('star', [(0, u + 1) for u in range(6)])]:
        _, times, _, distance = tree_data(edges, False)
        sizes = [len(solve(edges, times, distance, t)) for t in range(4)]
        expect = [(7 + 2 * t + 1) // (2 * t + 2) for t in range(4)]
        assert sizes == (expect if name == 'path' else [6, 1, 1, 1])
        print("Seven-site", name, "at T = 0, 1, 2, 3")
        print("  k =", sizes)
        if name == 'path':
            print("  minimum bits for Q = 8:", [3 * max(0, 7 - 2 * k) for k in sizes])
        print("  perfect success denominators for Q = 8:", [8 ** (k - 1) for k in sizes])


if __name__ == "__main__":
    main()
