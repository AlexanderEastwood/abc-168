"""Exact Gaussian-integer certificate for nine first-stage directions."""
from math import comb
from itertools import combinations, product

SKY = [(0, 2), (1, 7), (2, 1), (3, -4), (4, 6), (5, -5), (6, 4), (7, 12), (8, -2)]
ZERO = (0, 0)


def sub(z, w):
    return z[0]-w[0], z[1]-w[1]


def mul(z, w):
    return z[0]*w[0]-z[1]*w[1], z[1]*w[0]+z[0]*w[1]


def conj(z):
    return z[0], -z[1]


def times(seq):
    p = (1, 0)
    for x in seq:
        p = mul(p, x)
    return p


def rank(rows):
    basis = {}
    for row in rows:
        for j in range(len(row)):
            entry = row[j]
            if entry == ZERO:
                continue
            if j not in basis:
                basis[j] = row
                break
            base = basis[j]
            row = [sub(mul(x, base[j]), mul(entry, y)) for x, y in zip(row, base)]
    return len(basis)


def poly(z, roots):
    return times(sub(z, w) for w in roots)


def verify(zs):
    circles = triples = mixed = pairs = 0
    for a, b, c, d in combinations(zs, 4):
        assert times((sub(a, c), sub(b, d), conj(sub(a, d)), conj(sub(b, c))))[1] != 0, (a,b,c,d)
        circles += 1
    for dark in combinations(zs, 3):
        active = [z for z in zs if z not in dark]
        rows = []
        for z in active:
            x = mul(poly(z, dark), conj(poly(z, [w for w in active if w != z])))
            y = mul(x, z)
            rows.append([(t, 0) for t in [x[1], x[0], y[1], y[0]]])
        assert rank(rows) == 4, dark
        triples += 1
    for dark in combinations(zs, 4):
        active = [z for z in zs if z not in dark]
        rows = []
        for z in dark:
            row = []
            for w in active[1:]:
                roots = [x for x in active if x != w]
                num = times(((0, 1), poly(w, dark), poly(z, roots)))
                den = poly(w, roots)
                # Multiply each column by its positive squared denominator.
                row.append(mul(num, conj(den)))
            rows.append(row)
            assert rank([row,list(map(conj,row))]) == 2, dark
            pairs += 1
        for choices in product([False, True], repeat=4):
            mat = [list(map(conj, row)) if flip else row for row,flip in zip(rows, choices)]
            assert rank(mat) == 4, (dark, choices)
            mixed += 1
    print("Nonreal cross ratios:", circles)
    print("Six active evaluations, real rank tests:", triples)
    print("Four dark nodes, mixed determinants and individual real rank tests:", mixed, pairs)


def counts():
    # Verify the dimension recurrence for the range used by the proof.
    def bound(a, b, d, e):
        if d and e and (d >= b or e >= a):
            return 0
        return comb(a-1+d-e, d)*comb(b-1+e-d, e)
    for a, b in product(range(1, 6), repeat=2):
        for d in range(1, b):
            for e in range(1, a):
                assert bound(a, b, d, e) == (bound(a-1, b, d, e) +
                                              bound(a, b-1, d-1, e))
    n = sum(bound(5, 5, i, i) for i in range(5))
    assert n == comb(8, 4) == 70
    triples = 16*comb(n, 2)+48*n+1
    assert triples == 42001
    print("Fiber bound and sufficient number of triples:", n, triples)


if __name__ == '__main__':
    verify(SKY)
    counts()
