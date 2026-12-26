"""Direct tests of cyclic projection energies on square grids. Python 3.9+."""
from itertools import groupby
from math import gcd, lcm, prod
from pathlib import Path
from runpy import run_path

rank = run_path(str(Path(__file__).with_name('farey.py')))['rank']


def divisors(n):
    return [i for i in range(1, n+1) if n % i == 0]


def primes(n):
    return [p for p in divisors(n) if len(divisors(p)) == 2]


def directions(n):
    return n*prod(p+1 for p in primes(n))//prod(primes(n))


def lag_classes(m):
    return len({min(t, -t % m) for t in range(m) if gcd(m, t) == 1})


def prediction(n, h, *, local_signs=False, omit_radical=False):
    g = gcd(n, h)
    m = n//g
    def chars(t):
        if local_signs:
            return prod(lag_classes(max(d for d in divisors(t)
                                        if all(q == p for q in primes(d))))
                        for p in primes(t))
        return lag_classes(t)
    f = directions(n)*chars(m)
    r = directions(n)
    exact = {}
    radical = 1 if omit_radical else prod(primes(m))
    for d in divisors(m):
        exact[d] = chars(d)-sum(count for t, count in exact.items() if d % t == 0)
        assert exact[d] >= 0
        if d != 1:
            r += exact[d]*directions(g*lcm(d, radical))
    return f, r


def direct(n):
    """Enumerate all primitive normals, all displacements."""
    points = [(x, y) for x in range(n) for y in range(n)]
    return [bytes((a*x+b*y) % n for x, y in points)
            for a in range(n) for b in range(n) if gcd(a, b, n) == 1]


def kernels(dot, n, h):
    """One byte per signed coefficient, stored in two's complement."""
    table = bytearray(256)
    table[0] = 2
    table[h] = table[n-h] = 254 if h == n-h else 255
    return {row.translate(table) for row in dot}


def dimension(rows):
    """Rank of the Gram matrix obtained from raw signed displacement rows."""
    positive = bytes(int(i == 2) for i in range(256))
    # An invertible row operation improves sparsity. Group the measured
    # rows by positive support. Keep each group sum and every difference
    # from the first member. This preserves the rational row space for
    # *any* grouping, independently of the proposed character formula.
    def support(row):
        return row.translate(positive)
    columns = [[] for _ in range(len(next(iter(rows))))]
    offset = 0
    for _, group in groupby(sorted(rows, key=lambda row: (support(row), row)), support):
        start = offset
        base, total = {}, {}
        for row in group:
            delta = dict(base)
            for j, byte in enumerate(row):
                if byte:
                    value = byte if byte < 128 else byte-256
                    total[j] = total.get(j, 0)+value
                    delta[j] = delta.get(j, 0)+value
            if offset == start:
                base = {j: -v for j, v in delta.items()}
            else:
                for j, v in delta.items():
                    if v:
                        columns[j].append((offset, v))
            offset += 1
        for j, v in total.items():
            if v:
                columns[j].append((start, v))
    assert offset == len(rows)
    gram = [{} for _ in rows]
    for column in columns:
        for i, a in column:
            current = gram[i]
            for j, b in column:
                current[j] = current.get(j, 0)+a*b
    return rank({j: v for j, v in row.items() if v} for row in gram)


def check(n):
    dot = direct(n)
    seen = {}
    for h in range(1, n):
        g = gcd(h, n)
        rows = kernels(dot, n, h)
        if g not in seen:
            seen[g] = (rows, dimension(rows))
        old, r = seen[g]
        assert rows == old
        assert (len(rows), r) == prediction(n, h), (n, h, len(rows), r, prediction(n, h))
    print(f"N={n}", ' '.join(f"{g}:{len(rows)}/{r}" for g, (rows, r) in seen.items()),
          flush=True)
    return seen


def histogram(n, h, t):
    """Two unit pixels in projection bins 0 and t, including coincidence."""
    bins = [0]*n
    bins[0] += 1
    bins[t] += 1
    return sum((bins[(i+h) % n]-v)**2 for i, v in enumerate(bins))


def audit():
    sides = [*range(2, 37), 40, 42, 45, 48, 60, 64]
    total = 0
    ranks = 0
    print("N, then gcd(lag,N):distinct/rank for every nonzero lag.")
    for n in sides:
        observed = check(n)
        for h in range(1, n):
            for t in range(n):
                kernel = 2*(t == 0)-(t == h)-(t == n-h)
                assert histogram(n, h, t) == 4+2*kernel
        ranks += len(observed)
        total += n-1
    print(f"Checked {len(sides)} sides, {total} lags, {ranks} exact eliminations.")
    print("Negative controls. Correct, independent signs, omitted radical.")
    for n, h in [(12, 1), (15, 1), (24, 1), (40, 2), (60, 1)]:
        right = prediction(n, h)
        split = prediction(n, h, local_signs=True)
        reduced = prediction(n, h, omit_radical=True)
        assert right != split
        if n != 12:
            assert right != reduced
        print(f"N={n} h={h}", right, split, reduced)
    # 5 is +1 modulo 4 and -1 modulo 3. Its global sign is distinct.
    assert histogram(12, 1, 1) == 2 and histogram(12, 1, 5) == 4
    # At order two, the same bin contributes twice.
    assert histogram(8, 4, 4) == 0
    print("PASS")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please enable Python assertions.")
    audit()
