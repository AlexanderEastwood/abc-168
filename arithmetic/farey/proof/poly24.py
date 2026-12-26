#!/usr/bin/env python3
"""Exact fourth-moment and characteristic-polynomial audit of Farey adjacency.

Run with Python 3.9+ and its standard library:
    python3 -B poly24.py
    python3 -B poly24.py --include-45

All polynomials internally use ascending powers. The direct calculation sees
only the full determinant adjacency matrix. It chooses an annihilator by
rational elimination on one cyclic subspace, then tests it on *every* basis
vector. It also measures traces on every diagonal entry. Only after those
checks does it use the recurrence and Newton identities. The product matrices
are built separately. No eigensolver, rounded values, transitivity assumption,
or preselected eigenvalue multiplicities enter the calculation.
"""
import argparse
from fractions import Fraction
from math import gcd, isqrt


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def representatives(n):
    """One lexicographically first sign per primitive orbit."""
    check(n > 2, "the two signs must be distinct")
    vertices = []
    primitive = 0
    for x in range(n):
        for y in range(n):
            if gcd(x, y, n) == 1:
                primitive += 1
                if (x, y) < (-x % n, -y % n):
                    vertices.append((x, y))
    check(2 * len(vertices) == primitive, "bad sign quotient")
    return vertices


def adjacency(n, signed=False):
    vertices = representatives(n)
    labels = {1: 1, n - 1: -1 if signed else 1}
    matrix = [[labels.get((x * b - y * a) % n, 0) for a, b in vertices]
              for x, y in vertices]
    sign = -1 if signed else 1
    for i, row in enumerate(matrix):
        check(row[i] == 0 and sum(map(abs, row)) == n, "loop or wrong degree")
        check(all(t == sign * matrix[j][i] for j, t in enumerate(row)),
              "unexpected transpose")
    return matrix


def kron(a, b):
    return [[x * y for x in row_a for y in row_b] for row_a in a for row_b in b]


def verify_sheets(a, p, s, left, right):
    """Entrywise CRT check independent of characteristic-polynomial arithmetic."""
    def signed_index(n):
        out = {}
        for i, (x, y) in enumerate(representatives(n)):
            out[x, y] = i, 1
            out[-x % n, -y % n] = i, -1
        return out

    check(gcd(left, right) == 1, "expected coprime factors")
    first, second = signed_index(left), signed_index(right)
    width = len(second) // 2
    sheets = []
    for x, y in representatives(left * right):
        i, u = first[x % left, y % left]
        j, v = second[x % right, y % right]
        sheets.append((i * width + j, u * v))
    check(len(set(sheets)) == len(sheets) == len(a) == 2 * len(p) == 2 * len(s),
          "CRT labels failed to give the two sheets")
    for row, (i, u) in zip(a, sheets):
        check(all(2 * z == p[i][j] + u * v * s[i][j]
                  for z, (j, v) in zip(row, sheets)), "entrywise CRT mismatch")


def action(matrix):
    """Sparse action for symmetric matrices with entries in {-1,0,1}."""
    plus, minus = [], []
    for i, row in enumerate(matrix):
        check(len(row) == len(matrix), "matrix must be square")
        check(all(x in (-1, 0, 1) and x == matrix[j][i] for j, x in enumerate(row)),
              "expected a symmetric, signed adjacency")
        plus.append(tuple(j for j, x in enumerate(row) if x > 0))
        minus.append(tuple(j for j, x in enumerate(row) if x < 0))
    if not any(minus):
        def apply(v):
            at = v.__getitem__
            return [sum(map(at, pos)) for pos in plus]
    else:
        def apply(v):
            at = v.__getitem__
            return [sum(map(at, pos)) - sum(map(at, neg))
                    for pos, neg in zip(plus, minus)]
    return apply


def candidate(apply, n):
    """First rational linear dependence of e0, A e0, ..., as a polynomial."""
    basis = []
    v = [1] + [0] * (n - 1)
    for k in range(n + 1):
        w = list(map(Fraction, v))
        relation = [Fraction(0)] * k + [Fraction(1)]
        for pivot, column, coeffs in basis:
            c = w[pivot]
            if c:
                w = [x - c * y for x, y in zip(w, column)]
                for i, a in enumerate(coeffs):
                    relation[i] -= c * a
        if not any(w):
            check(all(t.denominator == 1 for t in relation), "nonintegral annihilator")
            return tuple(map(int, relation))
        i = next(j for j, x in enumerate(w) if x)
        basis.append((i, [x / w[i] for x in w], [t / w[i] for t in relation]))
        v = apply(v)
    raise ArithmeticError("missing linear dependence")


def audited_traces(apply, n, poly):
    """Test poly(A)e_i = 0 for all i, then extend trace powers exactly."""
    d = len(poly) - 1
    check(poly[-1] == 1 and 1 <= d <= n, "bad recurrence")
    traces = [0] * (d + 1)
    for i in range(n):
        v, residual = [0] * n, [0] * n
        v[i] = 1
        for k, c in enumerate(poly):
            traces[k] += v[i]
            if c:
                residual = [x + c * y for x, y in zip(residual, v)]
            if k < d:
                v = apply(v)
        check(not any(residual), f"candidate missed a component at column {i}")
    check(traces[0] == n and sum(x * y for x, y in zip(poly, traces)) == 0,
          "trace recurrence failed at its first step")
    for k in range(d + 1, max(n, 4) + 1):
        traces.append(-sum(poly[j] * traces[k - d + j] for j in range(d)))
    return traces


def characteristic(matrix):
    """Newton identities for det(x I - A), including repeated zero roots."""
    n = len(matrix)
    apply = action(matrix)
    relation = candidate(apply, n)
    traces = audited_traces(apply, n, relation)
    coeff = [1]
    for k in range(1, n + 1):
        numerator = -sum(coeff[k - i] * traces[i] for i in range(1, k + 1))
        c, rem = divmod(numerator, k)
        check(rem == 0, "nonintegral Newton coefficient")
        coeff.append(c)
    check(traces[1] == 0, "unexpected diagonal")
    return tuple(reversed(coeff)), relation, traces


def mul(f, g):
    prod = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        if a:
            for j, b in enumerate(g):
                prod[i + j] += a * b
    return tuple(prod)


def quotient(f, g):
    """Return f/g if the monic divisor divides exactly."""
    if len(f) < len(g):
        return None
    check(g[-1] == 1 and len(g) > 1, "expected monic divisor")
    residue = list(f)
    q = [0] * (len(f) - len(g) + 1)
    for i in reversed(range(len(q))):
        a = q[i] = residue[i + len(g) - 1]
        for j, b in enumerate(g):
            residue[i + j] -= a * b
    return None if any(residue) else tuple(q)


def factor(f, bound):
    """Exhaust the polynomial by monic irreducibles over the rationals.

    The search proposes linear and nonsquare quadratic factors. Exact division
    and reconstruction certify completeness for these examples. A leftover
    factor is a hard failure.
    """
    divisors = [(0, 1)]
    for a in range(1, bound + 1):
        divisors.extend([(-a, 1), (a, 1)])
    divisors.extend((-b, 0, 1) for b in range(2, bound**2 + 1) if isqrt(b)**2 != b)
    remaining, rebuilt, factors = f, (1,), {}
    for g in divisors:
        while (q := quotient(remaining, g)) is not None:
            factors[g] = factors.get(g, 0) + 1
            remaining, rebuilt = q, mul(rebuilt, g)
        if remaining == (1,):
            break
    check(remaining == (1,) and rebuilt == f, "incomplete polynomial factorization")
    return factors


def pretty(factors):
    terms = []
    for f, multiplicity in factors.items():
        if f == (0, 1):
            term = "x"
        elif len(f) == 2:
            term = f"(x{f[0]:+d})"
        else:
            term = f"(x^2{f[0]:+d})"
        terms.append(term if multiplicity == 1 else f"{term}^{multiplicity}")
    return " ".join(terms)


def audit(l, m, expected_match):
    n = l * m
    direct = adjacency(n)
    a, ann, traces = characteristic(direct)
    p = kron(adjacency(l), adjacency(m))
    s = kron(adjacency(l, True), adjacency(m, True))
    verify_sheets(direct, p, s, l, m)
    even, _, pe = characteristic(p)
    odd, _, po = characteristic(s)
    corrected = mul(even, odd)
    check(len(p) % 2 == 0 and isqrt(n)**2 != n, "expected even sector size and nonsquare N")
    printed = even
    for _ in range(len(p) // 2):
        printed = mul(printed, (-n, 0, 1))
    check(a == corrected, "signed-product polynomial fails")
    check((printed == a) == expected_match, "unexpected result for proposed spectrum")
    check(traces[2] == n * len(direct), "degree trace fails")
    check(traces[4] == pe[4] + po[4], "fourth moments disagree")
    check(len(a) - 1 == len(direct), "wrong characteristic degree")
    print(f"\nN={n} = {l} * {m}. Direct adjacency has {len(direct)} vertices.")
    print(f"Checked all {len(direct)**2} adjacency entries against the two-sheet split.")
    print(f"Verified monic annihilator of degree {len(ann)-1} on all columns.")
    print("Annihilator     ", pretty(factor(ann, n)))
    print("Direct det(xI-A)", pretty(factor(a, n)))
    print("Product sector  ", pretty(factor(even, n)))
    print("Signed sector   ", pretty(factor(odd, n)))
    print("Printed proposal", pretty(factor(printed, n)))
    print(f"All {len(a)} coefficients match signed correction. Printed match = {printed == a}.")
    for name, poly in (("direct", a), ("printed", printed)):
        mult = factor(poly, n).get((-n, 0, 1), 0)
        print(f"{name} +sqrt({n}) and -sqrt({n}) multiplicities {mult} each, {2*mult} combined.")
    proposed = pe[4] + len(p) * n**2
    print(f"Fourth traces direct {traces[4]}, printed {proposed}, difference {traces[4]-proposed}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--include-45", action="store_true", help="Also audit the larger odd counterexample.")
    options = parser.parse_args()
    check(characteristic(adjacency(3))[0] == (-3, -8, -6, 0, 1), "level 3 must be K4")
    print("Exact integer arithmetic over all vertices. K4 control passed.")
    audit(8, 3, False)
    audit(3, 5, True)
    if options.include_45:
        audit(9, 5, False)
