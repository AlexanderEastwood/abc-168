"""Finite proof of the eight-point lemma, plus exact reflection examples."""
from fractions import Fraction as F
from itertools import combinations, product

POINTS = tuple(range(8))
PAIRS = tuple(combinations(POINTS, 2))
TRIPLES = tuple(combinations(POINTS[1:], 3))


def sign_tables():
    """Every feasible triple orientation is visited, possibly others as well."""
    checks = {t: [] for t in TRIPLES}
    for four in combinations(POINTS[1:], 4):
        x, y, z, last = combinations(four, 3)
        checks[last].append((x, y, z))
    sign = {(0, i, j): 1 for i, j in combinations(POINTS[1:], 2)}

    def extend(k):
        if k == len(TRIPLES):
            yield sign.copy()
            return
        last = TRIPLES[k]
        for value in (1, -1):
            sign[last] = value
            for x, y, z in checks[last]:
                changes = ((sign[x] != sign[y]) + (sign[y] != sign[z])
                           + (sign[z] != value))
                if changes > 1:
                    break
            else:
                yield from extend(k + 1)
    yield from extend(0)


def sides(sign):
    """Sign of the oriented line i -> j at k."""
    def side(i, j, k):
        if k in (i, j):
            return 0
        orient = sign[tuple(sorted((i, j, k)))]
        return -orient if i < k < j else orient
    return {(i, j): tuple(side(i, j, k) for k in POINTS) for i, j in PAIRS}


def witness(S):
    """Two alternative last lines. They share an endpoint, so at most one
    can contain the intersection of the two fixed lines."""
    def cuts(L, M):
        a, b = M
        return S[L][a] != S[L][b]

    def inside(L, M):
        return cuts(L, M) or cuts(M, L)

    for p, q in combinations(PAIRS, 2):
        if p[0] in q or p[1] in q or not inside(p, q):
            continue
        rest = [k for k in POINTS if k not in p and k not in q]
        found = {}
        for r in combinations(rest, 2):
            if not (inside(p, r) and inside(q, r)):
                continue
            a, b = (k for k in rest if k not in r)
            # Exclude proportional sign triples at the spare points.
            if S[p][a]*S[p][b] == S[q][a]*S[q][b] == S[r][a]*S[r][b]:
                continue
            for k in r:
                if k in found:
                    return p, q, found[k], r
                found[k] = r
    raise AssertionError("Orientation without a witness")


def exhaustive():
    count = 0
    for sign in sign_tables():
        count += 1
        p, q, r, s = witness(sides(sign))
        assert len(set(p + q + r)) == len(set(p + q + s)) == 6
        assert len(set(r + s)) == 3
    assert count == 24698
    print(f"Eight-point lemma: witnesses for all {count} sign tables")


def line(x, y):
    """Coefficients A,B,C for A Y + B X + C = 0."""
    a, b = x
    c, d = y
    return c-a, b-d, d*a-c*b


def at(p, D):
    return D[0]*p[1] + D[1]*p[0] + D[2]


def meet(D, E):
    A, B, C = D
    a, b, c = E
    det = B*a - b*A
    assert det
    return F(A*c-a*C, det), F(b*C-B*c, det)


def square(D):
    A, B, C = D
    return A*C - F(B*B, 4)


def reflected_test(X):
    S = {}
    for i, j in PAIRS:
        D = line(X[i], X[j])
        row = [at(z, D) for z in X]
        assert row.count(0) == 2
        S[i, j] = [(t > 0)-(t < 0) for t in row]
    p, q, r, s = witness(S)
    a, b = (line(X[i], X[j]) for i, j in (p, q))
    if at(meet(a, b), line(X[r[0]], X[r[1]])) == 0:
        r = s
    L = [a, b, line(X[r[0]], X[r[1]])]
    indices = range(3)
    V = [meet(L[(i+1) % 3], L[(i+2) % 3]) for i in indices]
    assert all(y > x*x for x, y in V)
    L = [tuple(d if at(v, D) > 0 else -d for d in D)
         for D, v in zip(L, V)]
    assert all(at(v, D) > 0 and square(D) < 0 for D, v in zip(L, V))
    lhs, rhs = (X[k] for k in POINTS if k not in p + q + r)
    def pairs(z):
        return [(i, j) for i, j in combinations(indices, 2)
                if at(z, L[i])*at(z, L[j]) > 0]
    e, f = next((e, f) for e in pairs(lhs) for f in pairs(rhs) if e != f)
    center, = set(e) & set(f)
    weights = [1, 1, 1]
    for z, edge in ((lhs, e), (rhs, f)):
        i, = set(edge) - {center}
        weights[i] = F(at(z, L[center]), at(z, L[i]))
    ratios = [-w*square(D)/at(v, D) for w, D, v in zip(weights, L, V)]
    assert min(ratios) > 0
    x, y = [sum(v[k]*r for v, r in zip(V, ratios))/sum(ratios)
            for k in range(2)]
    # Keep a common, unnormalized positive Lorentz norm for all four.
    roots = [(1, -2*x, y)]
    for D in L:
        t = -at((x, y), D)/square(D)
        roots.append(tuple(a+t*b for a, b in zip(roots[0], D)))
    assert len(set(roots)) == 4
    assert all(Q[0] > 0 and square(Q) == y-x*x > 0 for Q in roots)
    for z in X:
        assert len({at(z, Q) for Q in roots}) < 4
        # Candidate intensities in the formal basis 1,s with s^2 = D.
        # Equal formal coefficients imply equal evaluations, even if D is square.
        D = (y - x*x)*(z[1] - z[0]*z[0])
        assert D > 0
        values = set()
        for signs in product((-1, 1), repeat=4):
            h, k = 1, 0
            for Q, sign in zip(roots, signs):
                u, v = F(at(z, Q), Q[0]), F(2*sign, Q[0])
                h, k = h*u+k*v*D, h*v+k*u
            values.add((h, k))
        assert len(values) <= 12


if __name__ == '__main__':
    exhaustive()
    # Projected menus. One is convex, one has several interior points.
    for points in ([(k, k*k+1) for k in range(8)],
                   [(0, 1), (-5, 29), (6, 42), (1, 51),
                    (2, 21), (0, 15), (-1, 17), (1, 30)]):
        for k in range(8):
            reflected_test(points[k:] + points[:k])
    print("16 exact reflection tests, each covering all eight positions")
    print("At most 12 values per position across 2,048 intensity evaluations")
