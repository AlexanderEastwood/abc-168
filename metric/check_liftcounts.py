"""Independent column-space enumeration for the routing tests, standard library."""
from collections import Counter


def col(name):
    return sum(1 << (int(i)-1) for i in name)


def group(slots, chosen):
    """Enumerate linear bijections preserving absence, multiplicity and selection."""
    colors = {col(t): (n, t in chosen) for t, n in Counter(slots).items()}
    selected = tuple(map(col, chosen))
    span = [0]
    basis = []
    for t in colors:
        if t not in span:
            basis.append(t)
            span += [x ^ t for x in span]
    pairs = dict(zip(span, [colors.get(t) for t in span]))
    images = set()

    def extend(vals, depth):
        if depth == len(basis):
            f = dict(zip(span, vals))
            images.add(tuple(selected.index(f[t]) for t in selected))
            return
        a = basis[depth]
        for b in colors:
            if b in vals or colors[a] != colors[b]:
                continue
            added = [v ^ b for v in vals]
            if all(pairs[x ^ a] == pairs[y] for x, y in zip(span, added)):
                extend(vals + added, depth+1)
    extend([0],0)
    return images


def stats(perms, n):
    orbits = {frozenset(p[i] for p in perms) for i in range(n)}
    longest = 0
    for p in perms:
        for i in range(n):
            x, m = p[i], 1
            while x != i:
                x, m = p[x], m + 1
            longest = max(longest, m)
    return len(perms), sorted(map(len, orbits), reverse=True), longest


even = '4 124 134 234'.split()
odd = '14 24 34 1234'.split()
for extra, cube in [
    ('5 45', None),
    ('5 45 1', None),
    ('5 45 1', even + 2*odd),
    ('45 46 2345 346 1345 2346 12456', even + 2*odd),
    ('', even + 2*odd + ['1234', '1234']),
]:
    for half in [even, odd]:
        chosen = half + extra.split()
        slots = (cube or half) + extra.split()
        raw, lifted = group(chosen, chosen), group(slots, chosen)
        assert lifted <= raw
        print(len(slots), 'even' if half == even else 'odd',
              stats(raw, len(chosen)), '->', stats(lifted, len(chosen)))
        if len(slots) == 15:
            for p in sorted(lifted):
                print('  ', ''.join(str(i+1) for i in p))
