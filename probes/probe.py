"""Verify the finite claims in the one-step direction experiment.

Run with python3 probe.py (Python 3.10+, standard library only).
The record counts, orbits, supports and covariance checks are exact.
Logarithms appear only in the printed comparisons of resource costs.
"""
from collections import Counter, defaultdict
from itertools import combinations
from math import log2


def factors(n):
    out = []
    p = 2
    while n > 1:
        q = 1
        while n % p == 0:
            q *= p
            n //= p
        if q > 1:
            out.append((p, q))
        p += 1
    return out


def nlines(n):
    count = 1
    for p, q in factors(n):
        count *= q // p * (1 if p == 2 else p + 1)
    return count


def table(d, m):
    """Reachable labels, spinor representatives and all three branch permutations.

    The direction modulus m is a multiple of the side modulus d here.
    Reduce odd pairs modulo 2m so halving in the triple remains exact.
    """
    assert m % d == 0
    fac = factors(m)

    def key(x):
        u, v = x
        tri = (u*v % d, ((v*v-u*u)//2) % d, ((v*v+u*u)//2) % d)
        line = tuple(v*pow(u, -1, q) % q if u % p else
                     q + u*pow(v, -1, q) % q for p, q in fac)
        return tri, line

    reps = [(1, 3)]
    index = {key(reps[0]): 0}
    rows = []
    for u, v in reps:
        row = []
        for a, b in [(u, 2*u+v), (v, u+2*v), (v, 2*v-u)]:
            y = (a % (2*m), b % (2*m))
            name = key(y)
            if name not in index:
                index[name] = len(index)
                reps.append(y)
            row.append(index[name])
        rows.append(row)
    assert all(len(set(col)) == len(rows) for col in zip(*rows))
    return list(index), reps, rows


def projection(names, rows):
    """Index every direction and its hidden scales, then descend the moves."""
    groups = defaultdict(list)
    for i, (_, line) in enumerate(names):
        groups[line].append(i)
    assert len(set(map(len, groups.values()))) == 1
    index = {line:i for i, line in enumerate(groups)}
    fibers = list(groups.values())
    label = [index[line] for _, line in names]
    dirs = [[label[k] for k in rows[f[0]]] for f in fibers]
    assert all([label[k] for k in rows[i]] == dirs[label[i]] for i in range(len(rows)))
    return fibers, label, dirs


def orbitals(X, Y):
    """Orbit numbers under simultaneous moves on X times Y."""
    ids = [[-1]*len(Y) for _ in X]
    tick = 0
    for j in range(len(Y)):
        if ids[0][j] != -1:
            continue
        todo = [(0, j)]
        ids[0][j] = tick
        for x, y in todo:
            for a, b in zip(X[x], Y[y]):
                if ids[a][b] == -1:
                    ids[a][b] = tick
                    todo.append((a, b))
        tick += 1
    assert all(-1 not in row for row in ids)
    return ids


def check_small():
    # D(L) >= L/2, hence D(L) <= 56 implies L <= 112.
    events = []
    checked = 0
    for m in range(1, 113):
        if nlines(m) > 56:
            continue
        checked += 1
        names, _, rows = table(m, m)
        fibers, _, dirs = projection(names, rows)
        assert len(dirs) == nlines(m)
        ids = orbitals(rows, dirs)
        # By transitivity it suffices to fix the initial line at the root.
        split = Counter(len(set(ids[i][j] for i in fibers[0])) for j in range(len(dirs)))
        if set(split) != {1}:
            events.append((m, len(dirs), len(fibers[0]), dict(split)))
    assert events == [(m, 56, 21, {1:50, 3:6}) for m in (49, 98)]
    print("Low-direction moduli checked:", checked)
    print("Exceptions (L, D, scales, classes:outgoing lines):", events)


def hops(p, reps, c):
    """Two signed steps for each normalized residue. The sign is an extra bit."""
    q = p*p

    def name(u, v):
        # A pair up to multiplication by a unit congruent to +/-1 mod p.
        z = u if u % p else v
        t = min(z % p, (-z) % p)
        return (u*pow(z, -1, q) % q, v*pow(z, -1, q) % q, t)

    idx = {name(*x): i for i, x in enumerate(reps)}
    assert len(idx) == len(reps)
    edges = []
    for u, v in reps:
        a, b = (0, pow(u, -1, p)) if u % p else (-pow(v, -1, p), 0)
        assert (u*b-v*a) % p == 1
        edges.append(tuple(idx[name(u+t*p*a, v+t*p*b)] for t in (c, -c)))
    return edges


def check_p(p):
    names, reps, rows = table(p, p*p)
    fibers, label, dirs = projection(names, rows)
    h, D = len(fibers[0]), len(dirs)
    assert len(names) == h*D and h == (p-1)//2 and D == p*(p+1)
    edges = hops(p, reps, 1)
    cycle_counts = Counter()
    for i, pair in enumerate(edges):
        for z, k in enumerate(pair):
            assert names[i][0] == names[k][0]
            assert edges[k][1-z] == i
            for j, dest in enumerate(rows[i]):
                # B reverses the auxiliary sign; A and C preserve it.
                assert rows[k][j] == edges[dest][z ^ int(j == 1)]
        k = i
        for t in range(1, p+1):
            k = edges[k][0]
            if k == i:
                break
        assert k == i and t == p
        cycle_counts[names[i][0]] += 1
    assert set(cycle_counts.values()) == {p}
    counts = []
    for f in fibers:
        distinct = {frozenset(label[k] for k in edges[i]) for i in f}
        assert all(len(pair) == 2 for pair in distinct)
        assert len(set().union(*distinct)) == 2*len(distinct)
        counts.append(len(distinct))
    classes = counts[0]
    assert set(counts) == {h if p % 4 == 3 else h//2}
    bits = log2(classes)
    print(f"p={p:2}  directions={D:3}  scales={h:2}  N={len(names):4}  "
          f"readable classes={classes}  bits/state={bits/len(names):.8f}  "
          f"bits/log2(N)={bits/log2(len(names)):.8f}")
    return names, reps, rows, fibers, label, edges


def classify_7(names, reps, rows, fibers, label, edges):
    # A symmetric invariant support is a union of transpose-paired orbitals.
    ids = orbitals(rows, rows)
    n = len(rows)
    atom = lambda i, j: tuple(sorted((ids[i][j], ids[j][i])))
    atoms = {atom(0,j) for j in range(n)}

    def perfect(chosen):
        used = set()
        for i in fibers[0]:
            outputs = {label[j] for j in range(n) if atom(i,j) in chosen}
            if not outputs or outputs & used:
                return False
            used.update(outputs)
        return True

    winners = [t for t in atoms if perfect({t})]
    # Every larger valid support would contain two valid atoms with valid union.
    assert len(winners) == 3
    assert not any(perfect({a,b}) for a, b in combinations(winners,2))
    supports = {tuple(frozenset(j for j in range(n) if atom(i,j) == t)
                      for i in range(n)) for t in winners}
    assert supports == {tuple(map(frozenset, hops(7, reps, c))) for c in (1,2,3)}
    assert all(len({ids[0][j] for j in neighbors[0]}) == 1 for neighbors in supports)
    print("Perfect symmetric supports:", len(winners), "each of degree two")
    # The reflection about the common output fixes every scale there.
    for i in range(n):
        j = edges[edges[i][0]][0]
        assert {label[k] for k in edges[i]} & {label[k] for k in edges[j]} == {
            label[edges[i][0]]
        }
    # Three undirected cycles cover all edges on seven vertices in each cluster.
    groups = defaultdict(Counter)
    for i,(u,v) in enumerate(reps):
        coarse = v*pow(u, -1, 7) % 7 if u % 7 else 7
        for j in edges[i]:
            groups[coarse][tuple(sorted((label[i],label[j])))] += 1
    assert len(groups) == 8
    assert all(len(g)==21 and set(g.values())=={2} for g in groups.values())
    print("Eight copies of the complete seven-vertex graph, all 21 edges covered once")
    for i in fibers[0]:
        print("Input", names[i], "outgoing slopes", sorted(names[j][1][0] for j in edges[i]))


if __name__ == '__main__':
    check_small()
    for p in (3, 5, 7, 11, 13, 19):
        data = check_p(p)
        if p == 7:
            classify_7(*data)
