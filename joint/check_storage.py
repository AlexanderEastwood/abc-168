"""Exact checks of memory, spectra and Lie rank on the invariant triplet sector."""
from collections import defaultdict
from fractions import Fraction
from itertools import product


def reductions():
    # Column b is a list of (pair, rotor) basis labels, with a uniform
    # positive amplitude. Use the singlet plus traceless basis.
    columns = [[(0, 0)]]
    columns += [[(a, 8*(a-1)+b) for a in range(1, 9)] for b in range(1, 9)]
    kraus = defaultdict(list)
    for b, col in enumerate(columns):
        for a, label in col:
            kraus[label].append((a, b))
    # Each of 65 Kraus matrices has a different single supported entry.
    assert len(kraus) == 65
    assert all(len(t) == 1 for t in kraus.values())
    assert len({t[0] for t in kraus.values()}) == 65

    for b, c in product(range(9), repeat=2):
        pair, rotor = defaultdict(int), defaultdict(int)
        for (i, r), (j, s) in product(columns[b], columns[c]):
            if r == s:
                pair[i, j] += 1
            if i == j:
                rotor[r, s] += 1
        # Cross-sector terms vanish before their square roots are needed.
        if (b == 0) != (c == 0):
            assert not pair and not rotor
            continue
        scale = Fraction(1, len(columns[b]))
        pair = {k: v*scale for k, v in pair.items()}
        rotor = {k: v*scale for k, v in rotor.items()}
        if b == 0:
            assert pair == rotor == {(0, 0): 1}
        else:
            assert pair == ({(a, a): Fraction(1, 8) for a in range(1, 9)}
                            if b == c else {})
            assert rotor == {(8*a+b, 8*a+c): Fraction(1, 8) for a in range(8)}
    print("Both partial traces checked on 81 matrix units, Choi rank 65")


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def mul(a, b):
    return [[sum(x*y for x, y in zip(r, c)) for c in zip(*b)] for r in a]


def combo(a, b, x=1, y=-1):
    return [[x*u+y*v for u, v in zip(r, s)] for r, s in zip(a, b)]


def flat(a):
    return tuple(x for row in a for x in row)


def tr(a):
    return sum(r[i] for i, r in enumerate(a))


def transfer():
    # The eight traceless basis matrices with squared Frobenius denominators.
    def matrix_unit(i, j):
        return [[int(k == i and l == j) for l in range(3)] for k in range(3)]

    basis = [(matrix_unit(i, j), 1) for i in range(3) for j in range(3) if i != j]
    basis += [([[1, 0, 0], [0, -1, 0], [0, 0, 0]], 2),
              ([[1, 0, 0], [0, 1, 0], [0, 0, -2]], 6)]
    for i, j in product(range(8), repeat=2):
        x, den = basis[i]
        y, _ = basis[j]
        assert tr(x) == 0
        assert tr(mul(x, list(zip(*y)))) == (den if i == j else 0)
    kick = combo(matrix_unit(0, 0), eye(3), 2, -1)
    assert mul(kick, kick) == eye(3)
    scalar = Fraction(tr(kick)**2, 9)
    q = 1-scalar
    assert q == Fraction(8, 9)
    for i, j in product(range(3), repeat=2):
        z = matrix_unit(i, j)
        out = [[0]*3 for _ in range(3)]
        for f, den in basis:
            term = mul(mul(f, z), list(zip(*f)))
            out = combo(out, term, 1, Fraction(1, den))
        # Complete basis identity, checked also on coherences.
        assert out == combo(eye(3), z, int(i == j), Fraction(-1, 3))
        excited = combo(out, out, Fraction(3, 8), 0)
        if (i, j) == (0, 0):
            assert [excited[k][k] for k in range(3)] == [
                Fraction(1, 4), Fraction(3, 8), Fraction(3, 8)]
        # The physical pulse depolarizes the triplet exactly.
        reduced = combo(z, excited, scalar, q)
        assert reduced == combo(eye(3), z, Fraction(int(i == j), 3), 0)
    excess = q*(1-Fraction(3, 8))
    assert excess/(excess+Fraction(3, 8)) == Fraction(40, 67)
    print("One sign pulse: exact depolarization on 9 input units")
    print("Separable ceiling 3/8 of excitation, pulse excess 5/9, mixture limit 40/67")


def controls():
    ident, id3 = eye(9), eye(3)
    s = flat(id3)
    h0 = combo(ident, [[a*b for b in s] for a in s], 3, -1)
    assert mul(h0, h0) == combo(h0, h0, 3, 0)
    axes = [(1, 0, 0), (1, -1, 0), (0, 1, -1)]
    hs, kicks = [h0], []
    for n in axes:
        factor = 2//sum(t*t for t in n)
        k = combo([[factor*a*b for b in n] for a in n], id3)
        assert tr(k) == -1 and mul(k, k) == id3
        kicks.append(k)
        # 3 H_n = 3 H_0 + (I - k) tensor I_3 in row-major order.
        b = combo(id3, k)
        add = [[b[i//3][j//3]*int(i%3 == j%3) for j in range(9)]
               for i in range(9)]
        h = combo(h0, add, 1, 1)
        hs.append(h)
        assert h == list(map(list, zip(*h)))
        # Annihilating polynomial and four moments determine multiplicities.
        roots = (1, 3, 4, 5)
        mult = (1, 2, 1, 5)
        poly, power = ident, ident
        for m, a in enumerate(roots):
            poly = mul(poly, combo(h, ident, 1, -a))
            assert tr(power) == sum(c*r**m for r, c in zip(roots, mult))
            power = mul(power, h)
        assert not any(flat(poly))
    print("Three switched spectra for 3H: 1, 3 x 2, 4, 5 x 5")
    return hs, kicks


def orbit(kicks):
    queue, seen = [eye(3)], {flat(eye(3))}
    for g in queue:
        for k in kicks:
            h = mul(g, k)
            # Each generator therefore provides a nonorthogonal edge.
            assert sum(x*y for x, y in zip(flat(g), flat(h))) == -1
            if flat(h) not in seen:
                seen.add(flat(h))
                queue.append(h)
    assert len(seen) == 24
    f = list(seen)
    assert mul(list(zip(*f)), f) == combo(eye(9), eye(9), 8, 0)
    print("24 signed rotations, connected overlaps, sum of unscaled dyads = 8 I")


def lie_rank(gens, p):
    # Lie words with factors of i stripped off. A full rank over a prime
    # field certifies complex independence, hence real skew-Hermitian rank.
    basis = {}
    queue = []
    def insert(a):
        w = [t % p for t in flat(a)]
        for j, v in basis.items():
            if w[j]:
                w = [(x-w[j]*y) % p for x, y in zip(w, v)]
        if any(w):
            j = next(k for k, x in enumerate(w) if x)
            inv = pow(w[j], -1, p)
            row = [(x*inv) % p for x in w]
            basis[j] = row
            queue.append([row[k:k+9] for k in range(0, 81, 9)])
    for g in gens:
        insert(g)
    for h in queue:
        for g in gens:
            insert(combo(mul(g, h), mul(h, g)))
            if len(basis) == 81:
                return 81
    return len(basis)


if __name__ == "__main__":
    reductions()
    transfer()
    generators, rotations = controls()
    orbit(rotations)
    for prime in (101, 1009):
        result = lie_rank(generators, prime)
        assert result == 81
        print("Full Lie rank modulo", prime, "=", result)
    print("PASS")
