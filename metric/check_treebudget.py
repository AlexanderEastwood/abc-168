"""Compare exact group costs with direct spanning tree allocations."""
from itertools import combinations, combinations_with_replacement, product
from random import Random


def partitions(vertices):
    """Each set partition in insertion order."""
    if not vertices:
        yield ()
        return
    last = vertices[-1]
    for blocks in partitions(vertices[:-1]):
        yield blocks + (last,)
        for i, part in enumerate(blocks):
            yield blocks[:i] + (part + last,) + blocks[i + 1:]


def mixed(vertices, edges, u, y, b):
    count, worst = 0, None
    witness = None
    for parts in partitions(vertices):
        for weights in product((0, 1, 2), repeat=len(parts)):
            if sum(weights) <= 2:
                continue
            owner = {v: i for i, p in enumerate(parts) for v in p}
            w = {v: weights[owner[v]] for v in vertices}
            lhs = sum((2 - w[v]) * y[v] for v in vertices)
            lhs += sum(max(0, w[i] + w[j] - 2) * u[i+j]
                       for i, j in edges if owner[i] != owner[j])
            rhs = (sum(weights) - 2) * b
            if worst is None or lhs - rhs < worst:
                worst = lhs - rhs
                witness = parts, weights
            count += 1
    return count, worst, witness


def price(e, fine, coarse):
    i, j = e
    if coarse[i] != coarse[j]:
        return int(i in fine) + int(j in fine)
    return int(i in fine and j in fine and fine[i] != fine[j])


def graph_test():
    vertices = 'ABCD'
    edges = [''.join(e) for e in combinations(vertices, 2)]
    for b, side in [(1, 0), (8, 1)]:
        u = {e: side if e in ('AD','BD') else (2 * b if e == 'CD' else b)
             for e in edges}
        y = dict(zip(vertices, (0, 0, b, b)))
        count, worst, witness = mixed(vertices, edges, u, y, b)
        assert worst >= 0, (worst, witness)
        fine = dict(D=0)
        coarse = dict(A=0, B=1, C=2, D=2)
        cost = sum(price(e, fine, coarse)*u[e] for e in edges)
        assert cost == 2 * side
        assert sum(y[v] for v in vertices if v not in fine) + cost < 2 * b
        print(f"b={b} side={side} mixed checks={count} all pass, "
              f"ABC needs {2*b-cost} bits, has {b}")


def verify_ranks():
    total = feasible = comparisons = 0
    rng = Random(360168)
    for n in (3, 4, 5):
        vertices = 'ABCDE'[:n]
        edges = [''.join(x) for x in combinations(vertices, 2)]

        def connected(tree):
            seen = set(vertices[:1])
            for _ in vertices:
                for e in tree:
                    if seen.intersection(e):
                        seen.update(e)
            return len(seen) == n

        trees = [t for t in combinations(edges, n-1) if connected(t)]
        assert len(trees) == n**(n-2)

        def cuts(x, allowed):
            for parts in partitions(x):
                owner = {v: i for i, part in enumerate(parts) for v in part}
                indices = [i for i, e in enumerate(edges)
                           if allowed(e) and owner[e[0]] != owner[e[1]]]
                yield len(x) - len(parts), indices, owner

        everything = list(cuts(vertices, lambda e: True))
        tests = []
        for included in product((False, True), repeat=n):
            d = {v for v, yes in zip(vertices, included) if yes}
            u = ''.join(v for v in vertices if v not in d)
            inner = list(cuts(u, lambda e: set(e) <= set(u)))
            outer = list(cuts(vertices, lambda e: not set(e) <= d))
            tests.append((d, inner, outer, [len(d.intersection(e)) for e in edges]))
        for b in (1, 2):
            allocations = set()
            for crop in combinations_with_replacement(trees, b):
                allocations.add(tuple(sum(e in t for t in crop) for e in edges))
            trials = (product(range(b+1), repeat=len(edges)) if n < 5 else
                      [tuple(rng.randrange(b+1) for e in edges) for _ in range(36)])
            for cap in trials:
                total += 1

                def get_rank(family):
                    vals = [(b*a + sum(cap[j] for j in ix), part)
                            for a, ix, part in family]
                    r = min(v for v, _ in vals)
                    return r, [p for v, p in vals if v == r]

                valid = [use for use in allocations
                         if all(x <= y for x, y in zip(use, cap))]
                assert bool(valid) == (get_rank(everything)[0] == b*(n-1))
                if not valid:
                    continue
                feasible += 1
                for d, inner, outer, prices in tests:
                    r0, aa = get_rank(inner)
                    r1, bb = get_rank(outer)
                    assert any(all(a[i] != a[j] or z[i] == z[j]
                                   for i, j in combinations(a, 2))
                               for a in aa for z in bb)
                    optimum = min(sum(x*w for x, w in zip(use, prices))
                                  for use in valid) - b*len(d)
                    assert optimum == 2*b*(n-1) - b*len(d) - r0 - r1
                    comparisons += 1
    print("Edge budgets:", total, "feasible:", feasible)
    print("Group minima equal the nested rank bound:", comparisons)


def bowtie():
    # The 16-bit example, complete graph.
    family = [set(('AC', 'BC', 'CD', 'DE')) for _ in range(16)]
    for tree, edge in zip(family, ('AD', 'AE', 'BD', 'BE')):
        tree.remove(edge[0]+'C')
        tree.add(edge)
    for a, b in combinations("ABCDE", 2):
        cap = 1 if a in 'AB' and b in 'DE' else 16
        assert sum(a+b in tree for tree in family) <= cap
    cost = sum(sum(v in e for e in tree)-1 for tree in family for v in 'ABC')
    assert cost == 2*16-4 == 28
    print("Two triangles with four extra links, group cost:", cost)


if __name__ == "__main__":
    graph_test()
    verify_ranks()
    bowtie()
