"""Exact response and worst-input checks using rational frames."""
from fractions import Fraction as Q
from itertools import product


def diagonal(a):
    return [[x if i == j else 0 for j in range(len(a))] for i, x in enumerate(a)]


def tr(a):
    return list(map(list, zip(*a)))


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def sub(a, b):
    return [[x-y for x, y in zip(r, s)] for r, s in zip(a, b)]


def gram(a):
    return mul(tr(a), a)


def main():
    j = [[int((i+3) % 6 == k) for k in range(6)] for i in range(6)]
    # Signed frame [I I; I/2 -I/2] after a nontrivial wedge isometry.
    frame = [[int(i == k % 3) for k in range(6)] for i in range(3)]
    frame += [[Q((1 if k < 3 else -1)*int(i == k % 3), 2) for k in range(6)]
              for i in range(3)]
    shear = [[int(i == k) for k in range(6)] for i in range(6)]
    shear[0][5], shear[2][3] = 2, -2
    frame = mul(shear, frame)
    assert mul(mul(tr(frame), j), frame) == diagonal([1]*3+[-1]*3)
    pairs = [(Q(1), Q(0)), (Q(4, 5), Q(3, 5)), (Q(3, 5), Q(4, 5)),
             (Q(0), Q(1)), (Q(12, 13), Q(5, 13))]
    count = sharp = 0
    for inputs in product(pairs, repeat=3):
        a, b = (diagonal(list(xs)) for xs in zip(*inputs))
        responses = a + b
        ft = mul(j, mul(frame, a + [[-x for x in row] for row in b]))
        assert mul(tr(frame), ft) == responses
        assert gram(responses) == diagonal([1]*3)
        assert mul(mul(tr(ft), j), ft) == sub(gram(a), gram(b))
        eigen = [x*x-y*y for x, y in inputs]
        u, v = min(inputs), max(inputs)
        delta = (1-sum(x*y for x, y in zip(u, v)))/2
        assert (delta == 0) == (min(eigen) == max(eigen))
        if max(map(abs, eigen)) == 1:
            assert max(eigen)-min(eigen) == 8*delta*(1-delta)
            sharp += 1
        # Bisector support inequality on every column.
        for x, y in inputs:
            assert x*(u[0]+v[0])+y*(u[1]+v[1]) >= 2*(1-delta)
        count += 1
    print("Balanced frames, Gram identities and bisector tests:", count)
    print("Minimal response spread identities:", sharp)
    # Zero and mixed spectra with null rows, before balancing.
    for signs in product((-1, 0, 1), repeat=3):
        # A null direction can carry a nonzero response on both sides.
        c = diagonal([int(i >= 0) for i in signs])
        d = diagonal([int(i <= 0) for i in signs])
        assert sub(gram(c), gram(d)) == diagonal(signs)
        assert all(gram(c+d)[i][i] > 0 for i in range(3))
    print("All 27 patterns of signed and null response axes")


if __name__ == '__main__':
    main()
