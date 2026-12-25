"""Second determinant calculation using forward Taylor series and exterior products.

Unlike the row-recursion proof this uses no polynomial divisions or pivoting.
It lifts cube roots of A and B before taking determinants, then checks
the normalization directly. Python 3.12 with python-flint 0.9.0.
"""

from flint import fmpz_mpoly_ctx, fmpq, fmpq_mat
from jetmatrix import build
from math import prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

ring = fmpz_mpoly_ctx.get(("u", "v", "x", "y", "z"))
zero = ring.constant(0)
one = ring.constant(1)
FULL = (1 << 14) - 1
BASE = tuple(range(8, 14))
SPATIAL = tuple(range(8))


def lift_row(row, inactive):
    # Set u^3 = A, v^3 = B. The diagonal is (u^2/v, v^2/u, 1/(uv)).
    columns = []
    for f in row:
        terms = {}
        for (a, b, c, i, j, k), t in f.terms():
            if any((i, j, k)[:inactive]):
                continue
            key = (2 * a - b - c, 2 * b - a - c, i, j, k)
            terms[key] = terms.get(key, 0) + int(t)
        columns.append(terms)
    # Clear possible negative powers via a common power of (uv).
    shift = max([0] + [-min(key[:2]) for terms in columns for key in terms])
    return [
        ring.from_dict(
            {
                (i + shift, j + shift, x, y, z): value
                for (i, j, x, y, z), value in terms.items()
            }
        )
        for terms in columns
    ]


def append(exterior, row):
    # Coefficients of the wedge product indexed by occupied columns.
    out = {}
    entries = [(j, 1 << j, f) for j, f in enumerate(row) if f]
    for mask, value in exterior.items():
        for j, bit, f in entries:
            if mask & bit:
                continue
            sign = -1 if (mask >> (j + 1)).bit_count() % 2 else 1
            key = mask | bit
            out[key] = out.get(key, zero) + sign * value * f
    return {mask: value for mask, value in out.items() if value}


def normalize(det):
    if not det:
        return {}
    terms = det.to_dict()
    origin = [min(vector) for vector in zip(*terms)]
    result = {}
    for monomial, coeff in terms.items():
        power = tuple(n - m for n, m in zip(monomial, origin))
        degree = tuple(divmod(n, d) for n, d in zip(power, (3, 3, 2, 2, 2)))
        assert all(remainder == 0 for exponent, remainder in degree)
        result[tuple(exponent for exponent, remainder in degree)] = int(coeff)
    return result


def tails(inactive):
    if inactive == 2:
        yield (8, 9, 11, 13, 15, 21)
        yield (8, 9, 14, 15, 20, 21)
        for j in (14, 17, 19):
            yield tuple(sorted([8, 9, 11, 15, 21, j]))
        yield (8, 9, 11, 13, 14, 15)  # an additional vanishing minor
    elif inactive == 1:
        yield BASE
        for i in (8, 11, 13):
            yield tuple(t for t in BASE if t != i) + (15,)
        for i in (11, 13):
            for j in (17, 19):
                yield tuple(t for t in BASE if t not in (8, i)) + (15, j)
    else:
        yield BASE
        for i in (9, 10, 12):
            for j in (14, 17, 19):
                yield tuple(t for t in BASE if t != i) + (j,)


def forward_minors(matrix, inactive):
    rows = [lift_row(row, inactive) for row in matrix]
    spatial = {0: one}
    for i in SPATIAL:
        spatial = append(spatial, rows[i])
    for tail in tails(inactive):
        exterior = spatial
        for i in tail:
            exterior = append(exterior, rows[i])
        yield tail, exterior.get(FULL, zero), rows


def evaluate(poly, point):
    return sum(
        int(coef) * prod(x**n for x, n in zip(point, exp)) for exp, coef in poly.terms()
    )


def main():
    full = build()
    symbolic = {}
    rational = 0
    for case in (2, 1, 0):
        for tail, det, rows in forward_minors(full, case):
            symbolic[case, tail] = normalize(det)
            for u, v, x, y, z in [
                (2, 3, 1, -1, 4),
                (3, 3, 2, 1, -2),
                (1, 2, 3, 4, 5),
                (3, 2, 4, -5, 6),
            ]:
                # For two and three active eigenspaces, keep the two active
                # axes distinct. The first case also probes repeated entries.
                if case != 2 and u == v:
                    continue
                point = tuple(map(fmpq, (u, v, x, y, z)))
                mat = [[evaluate(f, point) for f in rows[i]] for i in SPATIAL + tail]
                assert fmpq_mat(mat).det() == evaluate(det, point)
                rational += 1
    assert len(symbolic) == 24
    print(
        "Exterior products computed for 24 minors, with",
        rational,
        "rational evaluations.",
    )
    rows = [lift_row(row, 2) for row in full]
    value = {0: one}
    for i in SPATIAL:
        value = append(value, rows[i])

    def count_vanishing(start, need, current):
        if need == 0:
            assert not current
            return 1
        return sum(
            count_vanishing(i + 1, need - 1, append(current, rows[i]))
            for i in range(start, 21 - need)
        )

    assert count_vanishing(8, 6, value) == 924
    print("All 924 axial completions vanish by exterior multiplication.")

    # Import the original implementation only after the second calculation.
    import bound

    for (case, tail), calc in symbolic.items():
        f = bound.minor(tail, case)
        ref = {}
        if f:
            for (a, b, c, i, j, k), t in bound.hom(f).terms():
                assert c == 0
                ref[a, b, i, j, k] = int(t)
        assert ref == calc, (case, tail)
    print("All 24 normalized polynomials match the row-recursion minors.")


if __name__ == "__main__":
    main()
