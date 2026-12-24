"""Curvature map on a four-dimensional base, with integer certificates.

Coordinates use small Gaussian integers, all exactly representable by Python
complex. No numerical rank thresholds are used. Elimination is over F_101.
"""
from itertools import combinations
from math import comb

if not __debug__:
    raise SystemExit('Checks require Python without -O.')

N = 5
PLAIN = list(combinations(range(4), 2))
BLOCK = [(0, 1), (2, 3), (2, 4), (3, 4)]
MIXED = [(i, j) for i in range(2) for j in range(2, 5)]


def hermitian(diag=(), block=(), mixed=()):
    a = [[0]*N for _ in range(N)]
    if diag:
        assert len(diag) == N and sum(diag) == 0
        for k, x in enumerate(diag):
            a[k][k] = x
    for pairs, values in ((BLOCK, block), (MIXED, mixed)):
        if values:
            assert len(values) == len(pairs)
            for (i, j), z in zip(pairs, values):
                a[i][j], a[j][i] = z, z.conjugate()
    return a


def unit(n, i, z=1):
    return [z*int(i == j) for j in range(n)]


def basis():
    diag = [hermitian(unit(4, i)+[-1]) for i in range(4)]
    block = [hermitian(block=unit(4, i, z)) for i in range(4) for z in (1, 1j)]
    mixed = [hermitian(mixed=unit(6, i, z)) for i in range(6) for z in (1, 1j)]
    return diag+block+mixed, mixed


def projected(a, b):
    # Twelve real coordinates for the diagonal blocks of [a,b].
    def element(i, j):
        return sum(a[i][k]*b[k][j]-b[i][k]*a[k][j] for k in range(N))
    d = [element(i, i) for i in range(N)]
    assert sum(d) == 0 and all(z.real == 0 for z in d)
    v = [z.imag for z in d[:4]]
    for i, j in BLOCK:
        z = element(i, j)
        assert element(j, i) == -z.conjugate()
        v.extend((z.real, z.imag))
    assert all(x == int(x) and abs(x) < 1000000 for x in v)
    return tuple(map(int, v))


def field(H, Y):
    result = []
    for i, j in PLAIN:
        u, v = projected(Y[i], Y[j]), projected(H[i], H[j])
        result.extend(x-y for x, y in zip(u, v))
    return result


def zero_jet():
    # A regular preimage of zero. The tables give the real diagonal,
    # then complex upper entries in BLOCK and MIXED order.
    diag = [(0, 6, 12, 6, -24), (-6, 12, 0, -12, 6),
            (-12, -6, 0, 0, 18), (-6, 6, 6, -6, 0)]
    block = (6, 12j, -6+12j, 6-12j)
    mixed = [(12+6j, -6j, -6-12j, -12-12j, -12+12j, 6+12j),
             (12, 12-8j, 6-12j, 6+16j, 6, -9+18j),
             (6, 4, 18-36j, 2, -6, -9+18j),
             (12, 8-8j, -6+12j, 4+16j, -12, -3+6j)]
    Y = [hermitian(mixed=row) for row in mixed]
    top = list(mixed[0])
    top[0] += 6
    top[4] += 12
    H = [hermitian(diag[0], block, top)]
    H += [hermitian(diag[i], mixed=mixed[i]) for i in (1, 2, 3)]
    return H, Y


def jacobian(H, Y):
    # The map is affine in any single leg when the other three stay fixed.
    # Each unit increment therefore gives the exact derivative column.
    base = field(H, Y)
    for sign, group, directions in zip((-1, 1), (H, Y), basis()):
        for k in range(4):
            for b in directions:
                col = []
                for i, j in PLAIN:
                    if k == i:
                        col.extend(sign*x for x in projected(b, group[j]))
                    elif k == j:
                        col.extend(sign*x for x in projected(group[i], b))
                    else:
                        col.extend([0]*12)
                # Audit each analytical column against the actual polynomial.
                changed = group[:]
                changed[k] = [[x+y for x, y in zip(a, c)] for a, c in zip(group[k], b)]
                after = field(changed, Y) if sign < 0 else field(H, changed)
                assert col == [x-y for x, y in zip(after, base)]
                yield col


def rank(columns, p=101, certificate=None):
    pivots = {}
    for index, col in enumerate(columns):
        v = [x % p for x in col]
        for i in sorted(pivots):
            if v[i]:
                v = [(a-v[i]*b) % p for a, b in zip(v, pivots[i])]
        i = next((j for j, x in enumerate(v) if x), None)
        if i is not None:
            if certificate is not None:
                certificate.append(index)
            inv = pow(v[i], -1, p)
            pivots[i] = [x*inv % p for x in v]
    return len(pivots)


def example():
    # H in a real 3-plane. Only the first two fine levels rotate.
    H = [hermitian(diag=(0, 0, -1, 0, 1)),
         hermitian(block=unit(4, 1)),
         hermitian(mixed=unit(6, 0)),
         hermitian(mixed=unit(6, 1, -1))]
    Y = [hermitian() for _ in range(4)]
    # -[H0,H1] and -[H2,H3] both give e23-e32 on the fine plane.
    expected = [0]*72
    expected[6] = expected[66] = 1
    assert field(H, Y) == expected
    print('Metric example: two matching fine rotations, trace-square sum -4')


if __name__ == '__main__':
    example()
    H, Y = zero_jet()
    assert field(H, Y) == [0]*72
    print('Certified zero curvature in all 72 real coordinates')
    cols = list(jacobian(H, Y))
    assert len(cols) == 144 and all(len(c) == 72 for c in cols)
    selected = []
    r = rank(cols, certificate=selected)
    print('Exact derivative columns', len(cols), 'rank mod 101', r)
    assert r == 72
    assert rank([cols[i] for i in selected]) == 72
    print('Independent columns, zero based', selected)
    k = 47
    count = comb(k+4, 4)
    source = 35*(count-1)+12*(comb(k+5, 4)-1)
    assert source == 11995153 and 48*count-source == 47
    print('Order 47 derivative count: at most', source, 'versus', 48*count)
    k = 5
    wave = 36*(comb(k+3, 3)+comb(k+2, 3)-1)+12*(comb(k+5, 4)-1)
    assert wave == 5748 and 48*comb(k+4, 4)-wave == 300
    print('Wave solutions, order 5: at most', wave, 'versus', 48*comb(k+4, 4))
    wave -= comb(k+2, 2)+comb(k+1, 2)
    assert wave == 5712
    print('Excluding top relative-size derivatives gives', wave)
    print('PASS')
