"""Finite checks for the joint scanner and internal sign memory."""
from itertools import product

if not __debug__:
    raise RuntimeError("Run without optimization.")


def move(z, op):
    u, v = z
    return {"A": (u, 2*u+v), "B": (v, 2*v+u), "C": (v, 2*v-u),
            "S": (v, u), "D": (-u, v)}[op]


def line(z, q):
    u, v = z
    if u % 7:
        return v * pow(u, -1, q) % q
    return q + u * pow(v, -1, q) % q


def triple(z):
    u, v = z
    return u*v % 7, 4*(v*v-u*u) % 7, 4*(v*v+u*u) % 7


def record(z):
    return triple(z), line(z, 49)


def principal_quotients():
    pairs = {record((u, v)): (u, v)
             for u, v in product(range(49), repeat=2) if u % 7 or v % 7}
    assert len(pairs) == 168
    keys = list(pairs)
    index = {x: i for i, x in enumerate(keys)}
    steps = [[index[record(move(pairs[z], op))] for z in keys] for op in "ASD"]
    assert all(len(set(row)) == 168 for row in steps)
    # Identify the base with one arbitrary input, close under the three moves,
    # and check exactly which distinctions are lost.
    sizes = set()
    origin = index[record((1, 0))]
    projections = [
        lambda x: 0, lambda x: line(pairs[x], 7), lambda x: x[0],
        lambda x: x[1], lambda x: x,
    ]
    for target in range(168):
        parent = list(range(168))

        def root(i):
            while parent[i] != i:
                i = parent[i]
            return i

        stack = [(origin, target)]
        while stack:
            i, j = stack.pop()
            a, b = root(i), root(j)
            if a != b:
                parent[a] = b
                stack += [(row[a], row[b]) for row in steps]
        parts = [root(i) for i in range(168)]
        n = len(set(parts))
        sizes.add(n)
        proj = projections[[1, 8, 24, 56, 168].index(n)]
        labels = [proj(x) for x in keys]
        assert len(set(zip(parts, labels))) == len(set(labels)) == n
    assert sizes == {1, 8, 24, 56, 168}
    print("168 principal congruences, quotient counts:", *sorted(sizes))

    # Two synchronized slots, reporting both base triples and scanning at root.
    def summary(i, j):
        x, y = keys[i], keys[j]
        return x[0], y[0], x[1] if x[0] == y[0] else None

    for row in steps:
        induced = {}
        for i, j in product(range(168), repeat=2):
            curr = summary(i, j)
            nxt = summary(row[i], row[j])
            assert induced.setdefault(curr, nxt) == nxt
        assert len(induced) == len(set(induced.values())) == 720
    print("Synchronized pair: 720 labels on 28224 inputs, all three updates")


def projection():
    def chi(t, y):
        return (-1)**bin(t & y).count("1")

    count = 0
    for m in range(1, 7):
        n = 2**m
        for s, t in product(range(1, n), repeat=2):
            h = sum(-chi(s, y)*(1-chi(t, y)) for y in range(n))
            assert h == (n if s == t else 0)
            for k in range(2, 6):
                q = 7**k
                b = 7*(t+s*n)
                assert b*h*pow(n, -1, q) % q == (b % q if s == t else 0)
                count += 1
    print(f"Character projections through six controls and depth five: {count}")


def check_scale():
    count = 0
    for k in range(2, 5):
        q = 7**k
        for y in range(0, q, 7):
            a = 1+y
            inv = pow(a, -1, q)
            # Right side of V(1)L(y) = L(y/a) diag(a,1/a) V(1/a).
            assert tuple(v % q for v in (a, a*inv, y*inv*a, y*inv*a*inv+inv)) == (a, 1, y, 1)
            count += 1
    print(f"Exact local diagonal factorizations: {count}")


def subsets(mask):
    i = mask
    while i:
        yield i
        i = (i-1) & mask
    yield 0


def cost_tests():
    # Bits 0,...,6 label the seven nonzero binary incidence columns.
    columns = range(1, 8)
    mask = [1 << (t-1) for t in columns]
    rows = {t: sum(t << (3*i) for i in range(3) if (t >> i) & 1) for t in columns}
    parity = [0]*128
    cover = [0]*128
    pop = [bin(i).count("1") for i in range(128)]
    for i in range(1, 128):
        t = (i & -i).bit_length()
        tail = i & (i-1)
        parity[i] = parity[tail] ^ rows[t]
        cover[i] = cover[tail] | t

    cases = 0
    for active in range(128):
        if cover[active] != 7:
            continue
        subsets_a = list(subsets(active))
        # Enumerate the choices of scan directions and sign repairs directly.
        possible = {parity[j] for j in subsets_a}
        for B in {0, active, active & 5}:
            opt = {}
            for f in subsets_a:
                if cover[f] != 7:
                    continue
                for j in subsets_a:
                    w = 8**pop[f | j | B] * 7**pop[f]
                    opt[parity[j]] = min(w, opt.get(parity[j], w))
            # Independently enumerate coarse retention. A coarse set supports
            # a sign matrix iff it belongs to the span of its outer products.
            dp = {}
            for retained in subsets_a:
                if B & ~retained or cover[retained] != 7:
                    continue
                h = min(pop[f] for f in subsets(retained) if cover[f] == 7)
                w = 8**pop[retained] * 7**h
                values = {0}
                for t, bit in zip(columns, mask):
                    if retained & bit:
                        values |= {y ^ rows[t] for y in values}
                for y in values:
                    dp[y] = min(w, dp.get(y, w))
            assert dp == opt and set(opt) == possible
            cases += len(opt)
            if B == 0:
                if active == (1 | 2 | 8 | 64):
                    assert opt[rows[1] ^ rows[2] ^ rows[4]] == 28672
                if active == (1 | 2 | 4 | 8):
                    assert opt[rows[1] ^ rows[2] ^ rows[4]] == 56**3
    print(f"Joint sign and scan optimizations for three controls: {cases}")


def scan_test():
    z = (1, 3)
    states = []
    for op in "CCCCCCAB"*2:
        states.append(z)
        z = move(z, op)
    assert list(map(triple, states[:8])) == list(map(triple, states[8:]))
    assert len({line(x, 49) for x in states}) == 16
    table = {line(x, 49): y for x, y in zip(states, list(range(1, 9))+[9]+list(range(2, 9)))}
    for hits in range(1, 33):
        vals = [max([1] + [table[line(x, 49)]]*hits + [1]*(32-hits)) for x in states]
        p, q = 1, 1
        for a, b in zip(vals[:8], vals[8:]):
            p *= a
            q *= b
        assert len(set(vals[:8])) == len(set(vals[8:])) == 8
        assert q == p*9
    print("Common two-pass readout tested on 1 through 32 moving representatives")


def reset_test():
    # Compare a direct sum over eligible configurations to both closed forms.
    total = 0
    for n in range(1, 7):
        for i in range(1, n+1):
            for h in range(i+1):
                a, b, c = 24**n, 24**i, 7**h
                for ell in range(1, 8):
                    common = local = 0
                    for flags in product((0, 1), repeat=ell):
                        j = sum(flags)
                        configs = b**j * (a-b)**(ell-j)
                        common += configs * (c**ell if j == ell else 1)
                        local += configs * c**j
                    assert common == a**ell + b**ell*(c**ell-1)
                    assert local == (a + b*(c-1))**ell
                    lower = max(a, b*c)**ell
                    assert lower <= common <= min(2*lower, local)
                    if n > i and h > 0 and ell > 1:
                        assert common < local
                    total += 1
    print(f"Common reset versus separate starts: {total} exact counts")


if __name__ == "__main__":
    principal_quotients()
    projection()
    check_scale()
    cost_tests()
    scan_test()
    reset_test()
