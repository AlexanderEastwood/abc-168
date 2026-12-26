"""Independent finite checks, Python 3.9+ standard library only.

Start with the three moves on triples. Compute projective directions from the
triple entries themselves. Compare partitions on the actual orbit, including
a classification-free enumeration of admissible records for the small cases.
The larger checks exercise the depth family, not arbitrary record assignments.
Run: python3 -IB -S prime_test.py
"""
from itertools import combinations_with_replacement
from math import isqrt


def transitions(x, y, z):
    return ((x-2*y+2*z, 2*x-y+2*z, 2*x-2*y+3*z),
            (x+2*y+2*z, 2*x+y+2*z, 2*x+2*y+3*z),
            (-x+2*y+2*z, -2*x+y+2*z, -2*x+2*y+3*z))


def orbit(n, seed=(3, 4, 5), steps=transitions):
    start = tuple(c % n for c in seed)
    states, indices, edges = [start], {start: 0}, []
    for state in states:
        row = []
        for image in steps(*state):
            nxt = tuple(c % n for c in image)
            if nxt not in indices:
                indices[nxt] = len(states)
                states.append(nxt)
            row.append(indices[nxt])
        edges.append(tuple(row))
    assert all(len({row[j] for row in edges}) == len(states) for j in range(3))
    return states, edges


def number(values):
    """Canonical class numbers in order of first appearance."""
    ids = {}
    return tuple(ids.setdefault(v, len(ids)) for v in values)


def direction(x, y, z, p, n):
    # On a generating pair (a,b), x = ab, z-y = a^2, z+y = b^2.
    # Use disjoint charts. In the second one a/b is divisible by p.
    if (z-y) % p:
        return x * pow(z-y, -1, n) % n
    assert (z+y) % p
    r = x * pow(z+y, -1, n) % n
    assert r % p == 0
    return n+r


def check_partition(partition, base, edges):
    rows = {}
    for i, (a, b, c) in enumerate(edges):
        row = (base[i], partition[a], partition[b], partition[c])
        assert rows.setdefault(partition[i], row) == row


def close(equations, edges):
    """Least equivalence containing these pairs and respecting all moves."""
    parent = list(range(len(edges)))
    size = [1]*len(edges)

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    stack = list(equations)
    while stack:
        x, y = stack.pop()
        a, b = root(x), root(y)
        if a == b:
            continue
        if size[a] < size[b]:
            a, b = b, a
        parent[b] = a
        size[a] += size[b]
        stack.extend(zip(edges[x], edges[y]))
    return number(root(i) for i in range(len(edges)))


def enumerate_all(base, edges):
    # A generating permutation on a finite set has an inverse that is a
    # positive power. A word carrying state 0 to x can be inverted on the
    # orbit. Thus every equality x~y is the forward image of some 0~z.
    # Its principal congruence is included in any record containing 0~z.
    # All joins of those principal congruences exhaust the compatible set.
    principal = {close([(0, j)], edges)
                 for j, value in enumerate(base) if value == base[0]}
    records = set(principal)
    todo = list(records)
    for a in todo:
        for b in principal:
            joined = close(((0, j) for j in range(len(edges))
                            if a[j] == a[0] or b[j] == b[0]), edges)
            if joined not in records:
                records.add(joined)
                todo.append(joined)
    for record in records:
        check_partition(record, base, edges)
    return records


def check(p, exponent):
    assert p % 2 and p >= 3 and all(p % d for d in range(2, isqrt(p)+1))
    n = p**exponent
    states, edges = orbit(n)
    B = (p*p-1)//2
    assert len(states) == B*p**(2*exponent-2)
    assert all((x*x+y*y-z*z) % n == 0 for x, y, z in states)
    base = number((x % p, y % p, z % p) for x, y, z in states)
    slopes = [direction(*t, p, n) for t in states]
    depths, records, sizes = [], [], []
    for u in range(exponent):
        a = p**(u+1)
        triples = [(x % a, y % a, z % a) for x, y, z in states]
        for v in range(u, exponent):
            b = p**(v+1)
            r = number((t, w >= n, w % b) for t, w in zip(triples, slopes))
            check_partition(r, base, edges)
            depths.append((u, v))
            records.append(r)
            sizes.append(max(r)+1)
            assert sizes[-1] == B*p**(u+v)
    assert sizes[-1] == len(states)
    D = len(depths)
    index = {record: j for j, record in enumerate(records)}
    assert len(index) == D
    exhaustive = n <= 81
    if exhaustive:
        assert enumerate_all(base, edges) == set(records)

    # Look up the partition actually induced by each pair, without using
    # the maximum-depth rule to compute it. Then test the predicted join.
    join = [[None]*D for _ in records]
    for i, j in combinations_with_replacement(range(D), 2):
        actual = index[number(zip(records[i], records[j]))]
        assert depths[actual] == tuple(map(max, depths[i], depths[j]))
        join[i][j] = join[j][i] = actual
    recovers = [sum(1 << j for j in range(D) if join[i][j] == i) for i in range(D)]
    if exponent >= 2:
        # All proper summaries together still distinguish only the largest proper one.
        assert recovers[-2] == (1 << (D-1))-1

    # Every subfamily of distinct records. Repeated records do not add distinctions.
    # A pair recovers a family iff the pair's partition refines every member.
    pair_total = 0
    for mask in range(1, 1 << D):
        indices = [j for j in range(D) if (mask >> j) & 1]
        if len(indices) < 2:
            continue
        assert any((recovers[join[i][j]] & mask) == mask
                   for pos, i in enumerate(indices) for j in indices[pos+1:])
        pair_total += 1

    # Exact minima by multiset enumeration. No component has to be distinct.
    for q in (2, 3, 4):
        best = [q*len(states)+1]*D
        for subset in combinations_with_replacement(range(D), q):
            result = subset[0]
            for j in subset[1:]:
                result = join[result][j]
            cost = sum(sizes[j] for j in subset)
            for target in range(D):
                if recovers[result] & (1 << target):
                    best[target] = min(best[target], cost)
        for i, (u, v) in enumerate(depths):
            M = min(sizes[i]+B, B*(p**(2*u)+p**v))
            assert best[i] == M + (q-2)*B
        if q == 2:
            largest = f"{sizes[-2]}/{best[-2]}" if exponent >= 2 else '-'
    print(f"PASS {p}^{exponent} orbit={len(states)} records={D} "
          f"scope={'all' if exhaustive else 'depths'} subfamilies={pair_total} "
          f"top-proper/2-table-min={largest}")


def even_checks():
    def actions(x, y):
        return ((x, 2*x+y), (y, x+2*y), (y, 2*y-x))
    for n in (2, 4, 8, 16, 32):
        pairs, _ = orbit(n, (1, 3), actions)
        triples, _ = orbit(n)
        assert all(x % 2 == y % 2 == 1 for x, y in pairs)
        assert (1, 0) not in pairs
        assert all((a % 2, b % 2, c % 2) == (1, 0, 1) for a, b, c in triples)
        print(f"EVEN {n} reached-pairs={len(pairs)} primitive-pairs={n*n-(n//2)**2} "
              f"orbit={len(triples)} primitive (1,0) absent")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Enable assertions for these checks.")
    print("Every target, q=2,3,4. 'all' also enumerates every compatible partition.")
    for prime, max_power in ((3, 5), (5, 3), (7, 3), (11, 2), (13, 2)):
        for e in range(1, max_power+1):
            check(prime, e)
    even_checks()
