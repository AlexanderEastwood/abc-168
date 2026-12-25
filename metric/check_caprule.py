"""Exact integer checks of the covariant detector channels on two directions."""

from itertools import product
from math import acos, atan, isclose, sqrt

m = 64
indices = range(m)
cells = list(product(range(8), repeat=2))


def sign(w, x):
    # The eight Walsh rows provide an orthogonal basis for one direction.
    return (-1) ** bin(w & x).count("1")


def sector(a, b):
    return int(bool(a)) + 2 * int(bool(b))


def gram(frame):
    # The vectors of the frame are the columns of this real matrix.
    return [[sum(r[i] * r[j] for r in frame) for j in indices] for i in indices]


def test(mask):
    rows = [
        [sign(a, x) * sign(b, y) for x, y in cells]
        for a, b in cells
        if mask & (1 << sector(a, b))
    ]
    h = len(rows)
    d = h - 1
    assert rows[0] == [1] * m
    # Divide the columns by sqrt(m) to obtain the rank-one POVM vectors.
    # The first coordinate is the normalized blank, with probability 1/m.
    for i, r in enumerate(rows):
        for j, s in enumerate(rows):
            assert sum(a * b for a, b in zip(r, s)) == m * (i == j)
    w = gram(rows[1:])
    # The invariant projector is (J + W)/m. Its nonconstant sectors are
    # selected independently by bits 1, 2 and 3 of the mask.
    for i, (x, y) in enumerate(cells):
        for j, (u, v) in enumerate(cells):
            r, c = 8 * (x == u) - 1, 8 * (y == v) - 1
            assert w[i][j] == sum(
                a for k, a in enumerate([0, r, c, r * c]) if mask & (1 << k)
            )
        assert w[i][i] == d and sum(w[i]) == 0
    # Sweep z = tan(theta)/sqrt(d) = a/b. For input i, the pointer
    # vector is [b, a*rows[1][i], ...]/sqrt(b*b + d*a*a).
    # The constant and rotating coordinates are orthogonal. Verify the
    # exact coefficient identities for the channel on all matrix units.
    # (b*J + a*W)^T (b*J + a*W) = m*(b*b*J + a*a*W).
    ww = gram(w)
    assert all(ww[i][j] == m * w[i][j] for i, j in product(indices, repeat=2))
    for a, b in [(1, 13), (1, 4), (1, 2), (1, 1)]:
        norm = b * b + d * a * a
        corr = b + d * a
        for i in indices:
            amplitudes = [b + a * w[j][i] for j in indices]
            assert sum(v * v for v in amplitudes) == m * norm
            assert amplitudes[i] == corr
        # At the ceiling z=1 the correct probability is h/m.
        assert corr * corr - norm > 0
        assert h * norm - corr * corr == d * (b - a) ** 2
        # Verify the spherical angle numerically in addition to the identities.
        theta = atan(sqrt(d) * a / b)
        inverse = acos(1 / sqrt(h)) - acos(corr / sqrt(h * norm))
        assert isclose(theta, inverse, abs_tol=1e-13)
    name = "+".join(
        v for i, v in enumerate(["row", "column", "mixed"], 1) if mask & (1 << i)
    )
    # At the ceiling, output j on input 0 has probability (1+W[j,0])^2/(m*h).
    profile = tuple((1 + w[j][0]) ** 2 for j in (0, 1, 8, 9))
    assert profile[0] + 7 * (profile[1] + profile[2]) + 49 * profile[3] == m * h
    print(h, name, profile, "over", m * h)
    return h, profile


print("Peak success profiles in order: correct, same row, same column, neither")
results = [test(mask) for mask in range(3, 16, 2)]
assert sorted(h for h, p in results) == [8, 8, 15, 50, 57, 57, 64]
assert len(set(results)) == len(results)
assert (50, (2500, 36, 36, 4)) in results
assert (57, (3249, 1, 49, 1)) in results
assert (57, (3249, 49, 1, 1)) in results
print("All seven nonconstant sector choices and all 64 x 64 channel entries checked")


# At h=57, z=1/4, all incorrect answer probabilities coincide in
# the two designs. Compare the conditional map on |0><1| for outcome 0.
def coefficient(mask):
    def amp(i):
        x, y = cells[i]
        w = sum(
            sign(a, x) * sign(b, y)
            for a, b in cells
            if sector(a, b) and mask & (1 << sector(a, b))
        )
        return 4 + w

    weights = [amp(i) for i in indices]
    assert weights[0] == 60 and all(abs(a) == 4 for a in weights[1:])
    return weights[0] * weights[1]


assert [coefficient(mask) for mask in (11, 13)] == [240, -240]
print("At z=1/4 and h=57, identical probabilities but opposite conditional coherences")

from fractions import Fraction as F

for mask, target, unsorted in [(11, 64, 2), (13, 49, 1)]:
    # For each answer j and input i use the exact coefficient in units of 1/sqrt(288).
    def amp(j, i):
        x, y = cells[j]
        z, w = cells[i]
        return 15 if i == j else (-1 if (y == w if mask == 11 else x == z) else 1)

    pair = [(amp(j, 0), amp(j, 1)) for j in indices]
    assert sum(x * x for x, y in pair) == sum(y * y for x, y in pair) == 288
    assert F(sum(x * y for x, y in pair), 288) == F(unsorted, 9)
    x, y = pair[0]
    assert F(x * y, 288) == F(5 if mask == 11 else -5, 96)
    assert F((x + y) ** 2, 2 * (x * x + y * y)) == F(target, 113)
    print("Recombined, selected and unselected", F(target, 113), F(9 + unsorted, 18))


# Trace on the first-coordinate translation, computed with the actual projectors.
def control_trace(mask):
    perm = [8 * ((x + 1) % 7 if x < 7 else x) + y for x, y in cells]
    rows = [
        [sign(a, x) * sign(b, y) for x, y in cells]
        for a, b in cells
        if mask & (1 << sector(a, b))
    ]
    g = gram(rows)
    assert all(g[perm[i]][perm[j]] == g[i][j] for i in indices for j in indices)
    return F(sum(g[i][perm[i]] for i in indices), 64)


assert [control_trace(mask) for mask in (11, 13)] == [1, 8]
print("Two detector characters on the same translation: 1 and 8")


# Coordinate exchange interchanges the row and column sectors.
swap = [8 * y + x for x, y in cells]
invariant = []
for mask in range(3, 16, 2):
    g = gram(
        [
            [sign(a, x) * sign(b, y) for x, y in cells]
            for a, b in cells
            if mask & (1 << sector(a, b))
        ]
    )
    if all(g[swap[i]][swap[j]] == g[i][j] for i, j in product(indices, repeat=2)):
        invariant.append(g[0][0])
assert sorted(invariant) == [15, 50, 64]
assert F(15**2 + 1, 2 * 288) == F(113, 288)
print("With coordinate exchange, saturating ranks above one:", sorted(invariant))
print("Selected fraction without exchange: 113/288")


# Directly compare the two reading protocols for every ordered path pair.
# Coefficients are integers in units of 1/sqrt(288).
for axis in (0, 1):
    amplitudes = [
        [15 if i == j else -1 if i[axis] == j[axis] else 1 for j in cells]
        for i in cells
    ]
    overlaps = gram(amplitudes)
    for i, j in product(indices, repeat=2):
        if i == j:
            assert overlaps[i][j] == 288
            continue
        a, b = amplitudes[i][i], amplitudes[j][i]
        shared = cells[i][axis] == cells[j][axis]
        assert F(a * a + b * b, 576) == F(113, 288)
        assert F(2 * a * b, a * a + b * b) == F(-15 if shared else 15, 113)
        assert F(overlaps[i][j], 288) == F(1 if shared else 2, 9)
print(
    "Selected and unconditional interference verified on both designs and 4032 ordered distinct path pairs"
)
