"""Two-pass quartic sampling, exact arithmetic, no external dependencies."""
from fractions import Fraction as F
from itertools import product, permutations
from math import prod


def move(x, letter):
    u, v = x
    return {'A': (u, 2*u+v), 'B': (v, u+2*v), 'C': (v, 2*v-u)}[letter]


def sweep(word):
    x = (1, 3)
    for c in word:
        yield x
        x = move(x, c)
    yield x


def direction(x, m):
    u, v = x
    if u % 7:
        return v * pow(u, -1, m) % m
    return ('inf', u * pow(v, -1, m) % m)


def triple(x):
    u, v = x
    return (u*v % 7, (v*v-u*u)*4 % 7, (v*v+u*u)*4 % 7)


def times(a, b):
    x, y = a
    u, v = b
    return x*u-y*v, x*v+y*u


def evalrow(t, turn):
    # Real measurement row on 5 x 5 Hermitian matrices, in a scaled basis.
    v = [(F(1), F(0))]
    z = (5*t/13, 12*t/13) if turn else (t, F(0))
    for _ in range(4):
        v.append(times(v[-1], z))
    row = [x*x+y*y for x, y in v]
    for i in range(5):
        for j in range(i):
            row.extend(times(v[i], (v[j][0], -v[j][1])))
    return row


def rank(rows):
    piv = {}
    for row in rows:
        for i in range(len(row)):
            h = row[i]
            if h:
                if i not in piv:
                    piv[i] = [x/h for x in row]
                    break
                row = [x-h*y for x, y in zip(row, piv[i])]
    return len(piv)


def design(first, second):
    return rank([evalrow(F(t), turn)
                 for turn, seq in enumerate([first, second]) for t in seq])


def verify():
    count = split = 0
    for letters in product("ABC", repeat=8):
        a = list(sweep(letters*2))
        if len({direction(x, 7) for x in a[:8]}) != 8 or direction(a[8], 7) != 3:
            continue
        count += 1
        assert all(triple(x) == triple(y) for x, y in zip(a, a[8:16]))
        changes = direction(a[8], 49) != 3
        split += int(changes)
        assert len({direction(x, 49) for x in a[:16]}) == 8*(1+changes)
    print(f"Out of {3**8} words: {count} closed full scans, all repeat the triple")
    assert (count, split) == (32, 16)
    print(f"Changed fine direction: {split} scans")
    a = list(sweep('CCCCCCAB'*2))
    assert a[8] == (41, 95)
    assert len({direction(x, 49) for x in a[:16]}) == 16
    print('Coarse stops:', *(direction(x, 7) if x[0] % 7 else 'inf' for x in a[:8]))
    slopes = [F(v, u) for u, v in a[:16]]
    r, s = slopes[:8], slopes[8:]
    assert prod(r) != prod(s)
    print('Integer-pair slope products:', prod(r), prod(s))
    base = list(range(1, 9))
    shifted = [9]+base[1:]
    ranks = [design(r, s), design(base, shifted), design(base, base),
             design(base, [F(3, 2), F(4, 3)]+base[2:])]
    assert ranks == [16, 16, 15, 15]
    print('Hermitian row ranks for rational, shifted, repeated and equal-product scans:', *ranks)
    fine = {(triple((i, j)), direction((i, j), 49))
            for i, j in product(range(49), repeat=2) if i%7 or j%7}
    assert len(fine) == 168 and len({d for _, d in fine}) == 56


def magnetic():
    # Check the linear TT seed on a basis of magnetic parts, scaled by three.
    I = range(3)
    eps = {x: (-1)**sum(x[i] > x[j] for i in I for j in range(i+1, 3))
           for x in permutations(I)}
    for a, b in ((0, 0), (1, 1), (0, 1), (0, 2), (1, 2)):
        H = [[int((i, j) in ((a, b), (b, a))) - int(a == b and i == j == 2)
              for j in I] for i in I]
        def D(m, i, j):
            return sum(eps.get((m, i, k), 0)*H[k][j]+eps.get((m, j, k), 0)*H[k][i] for k in I)
        for l in I:
            assert sum(D(l, i, i) for i in I) == sum(D(i, i, l) for i in I) == 0
            for j in I:
                assert sum(eps.get((l, m, i), 0)*D(m, i, j) for m in I for i in I) == 3*H[l][j]
    print("Zero trace, divergence and correct curl on five magnetic basis elements")


def controls():
    # Same lookup, but change the word. Only a previously unseen triple gets slope nine.
    a = list(sweep("CCCCCCAB"+"AABBAAAA"))
    lookup = {direction(x, 7): i+1 for i, x in enumerate(a[:8])}
    assert triple(a[4]) == (1, 6, 3) and triple(a[12]) == (2, 5, 6)
    r = [9 if triple(x) == (2, 5, 6) else lookup[direction(x, 7)] for x in a[:16]]
    assert F(prod(r[8:]), prod(r[:8])) == F(9, 5) and design(r[:8], r[8:]) == 16
    print("Changing the second word: product ratio 9/5, only 24 states needed")

    # Two laps per meridian, now using the prime three.
    def label(x, modulus):
        u, v = x
        if u % 3:
            return v*pow(u, -1, modulus) % modulus
        return ('inf', u*pow(v, -1, modulus) % modulus)

    scans = list(sweep("B"*16))[:16]
    assert [label(x, 3) for x in scans] == [0, ("inf", 0), 2, 1]*4
    fine = [label(x, 9) for x in scans]
    assert fine[::4] == [3, 0, 6, 3] and fine[-4:] == fine[:4] and len(set(fine)) == 12
    table = dict(zip(fine, [1, 2, 3, 4, 5, 6, 7, 8, 9, 6, 7, 8]))
    r = [table[x] for x in fine]
    assert F(prod(r[8:]), prod(r[:8])) == F(9, 5) and design(r[:8], r[8:]) == 16
    print("Four laps of BBBB: product ratio 9/5, only 12 states needed")


if __name__ == '__main__':
    verify()
    magnetic()
    controls()
