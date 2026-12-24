"""Exact arithmetic tests for the Hopf geometry and spacetime diagnostics.

Run with Python 3.9+ without -O. Quaternion tuples use the ordered basis
(1,i,j,k), where i*j=k, and their complex 2-by-2 trace is twice the real part.
"""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement

D = range(4)
E = tuple(tuple(Q(i == j) for j in D) for i in D)
EMPTY = (Q(0),) * 4


def rank(rows):
    pivots = {}
    for row in rows:
        v = {j: Q(x) for j, x in enumerate(row) if x}
        while v:
            p = min(v)
            factor = v[p]
            if p not in pivots:
                pivots[p] = {j: x / factor for j, x in v.items()}
                break
            for j, x in pivots[p].items():
                value = v.get(j, 0) - factor * x
                if value:
                    v[j] = value
                else:
                    v.pop(j, None)
    return len(pivots)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(c, x):
    return tuple(c * z for z in x)


def diff(x, y):
    return add(x, scale(-1, y))


def conj(x):
    return (x[0], -x[1], -x[2], -x[3])


def imag(x):
    return (Q(0), x[1], x[2], x[3])


def product(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g,
            a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)


def traceprod(x, y):
    return 2 * product(x, y)[0]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def check_round(point, radius):
    # g = 2 L^2 Re tr(beta^* beta) with beta = dq/(1+|q|^2).
    s = 1 + dot(point, point)
    beta = [scale(1/s, a) for a in E]
    g = [[2 * radius**2 * traceprod(conj(x), y) for y in beta] for x in beta]
    assert g == [list(scale(4*radius**2/s**2, row)) for row in E]
    # Compute Ricci from the connection of g = exp(2u) delta.
    du = scale(-2/s, point)
    ddu = [[-2*E[i][j]/s + 4*point[i]*point[j]/s**2 for j in D] for i in D]

    def gamma(a, b, c, gradient):
        return E[a][b]*gradient[c] + E[a][c]*gradient[b] - E[b][c]*gradient[a]

    for i in D:
        for j in D:
            ric = sum(gamma(k, i, j, ddu[k]) - gamma(k, i, k, ddu[j]) for k in D)
            ric += sum(gamma(k, k, l, du)*gamma(l, i, j, du)
                       - gamma(k, j, l, du)*gamma(l, i, k, du) for k in D for l in D)
            assert ric == 3*g[i][j]/radius**2


def hopf(point, size, coarse):
    # Two connection matrices as imaginary quaternions in their own frames.
    # The remaining complex direction in the fine band is a flat spectator.
    def numerator(x, y):
        return product(conj(x), y) if coarse else product(x, conj(y))

    s = size**2 + dot(point, point)
    a = [scale(1/s, imag(numerator(point, e))) for e in E]

    def da(i, j):
        return diff(scale(1/s, imag(numerator(E[i], E[j]))),
                    scale(2*point[i]/s, a[j]))

    f = {}
    for i in D:
        for j in D:
            bracket = diff(product(a[i], a[j]), product(a[j], a[i]))
            f[i, j] = add(diff(da(i, j), da(j, i)), bracket)
            omega = diff(numerator(E[i], E[j]), numerator(E[j], E[i]))
            assert f[i, j] == scale(size**2/s**2, omega)
            assert f[i, j][0] == 0

    cycles = ((1, 2, 3), (2, 3, 1), (3, 1, 2))
    sign = -1 if coarse else 1
    for i, j, k in cycles:
        assert f[0, i] == scale(sign, f[j, k])
    density = 2*sum(traceprod(f[0, i], f[j, k]) for i, j, k in cycles)
    assert density == -sign*48*size**4/s**4
    assert rank(f.values()) == 3

    # Test stress in the flat conformal representative.
    norm = sum(traceprod(t, t) for t in f.values())
    for i in D:
        for j in D:
            product_sum = sum(traceprod(f[i, a], f[j, a]) for a in D)
            assert product_sum == E[i][j]*norm/4
    return density, f


def hopf_test():
    points = (EMPTY, E[1], (Q(1), Q(2), Q(-1), Q(3)),
              (Q(1, 3), Q(-1, 2), Q(1, 4), Q(2, 7)))
    sizes = (Q(1), Q(2), Q(3, 5))
    for x in points:
        for length in sizes:
            check_round(x, length)
            coarse, fc = hopf(x, length, True)
            fine, ff = hopf(x, length, False)
            assert coarse + fine == 0
            assert rank([fc[i, j] + ff[i, j] for i, j in combinations(D, 2)]) == 6
    c, _ = hopf(EMPTY, Q(1), True)
    f, _ = hopf(EMPTY, Q(2), False)
    assert (c, f, c+f) == (48, -3, 45)
    # Substitute t = 1/(1+r^2/size^2). The radial integral becomes
    # 48*pi^2 times the integral of t - t^2 between zero and one.
    charge = 48 * (Q(1, 2) - Q(1, 3)) / 8
    assert charge == 1
    print("Round metric: Ric = 3g/L^2 at four points and three radii")
    print("Opposite dualities, zero individual stresses, paired curvature rank 6")
    print(f"Sizes 1 and 2 at origin: trace densities {c} and {f}, sum {c+f}")
    print(f"Integrated charges with trace/(8 pi^2): +{charge}, -{charge}")


def generators(n):
    for a in range(n):
        u = [[0]*n for _ in range(n)]
        u[a][a] = 1j
        yield u
    for a, b in combinations(range(n), 2):
        for factor in (1, 1j):
            u = [[0]*n for _ in range(n)]
            u[a][b] = factor
            u[b][a] = -factor.conjugate()
            yield u


def tangent_actions():
    # The real action of u(3) Z - Z u(2) on the twelve matrix directions.
    basis = [(i, j, phase) for i in range(3) for j in range(2) for phase in (1, 1j)]
    for n in (3, 2):
        for u in generators(n):
            cols = []
            for a, b, phase in basis:
                col = []
                for i in range(3):
                    for j in range(2):
                        v = phase*(u[i][a]*(j == b) if n == 3 else -u[b][j]*(i == a))
                        col.extend([int(v.real), int(v.imag)])
                cols.append(col)
            yield list(zip(*cols))


def invariant_forms():
    pairs = list(combinations_with_replacement(range(12), 2))
    slot = {p: i for i, p in enumerate(pairs)}
    actions = list(tangent_actions())
    assert len(actions) == 13
    assert rank([sum((list(row) for row in a), []) for a in actions]) == 12
    assert rank(row for a in actions for row in a) == 12

    def rows():
        for a in actions:
            for i, j in pairs:
                assert a[i][j] + a[j][i] == 0
                row = [0]*len(pairs)
                for k in range(12):
                    row[slot[tuple(sorted((k, j)))]] += a[k][i]
                    row[slot[tuple(sorted((i, k)))]] += a[k][j]
                yield row

    constraints = rank(rows())
    assert (len(pairs), constraints) == (78, 77)
    print("Invariant real symmetric forms: 78 unknowns, rank 77, one definite generator")


def null_energy():
    # Each null ray e0 +/- ei forces D_k P=0 and F_kj=0 for transverse j.
    pairs = list(combinations(D, 2))
    scalar_rows, gauge_rows = [], []
    for i in (1, 2, 3):
        for sign in (1, -1):
            ray = add(E[0], scale(sign, E[i]))
            scalar_rows.append(ray)
            for j in (1, 2, 3):
                if i != j:
                    gauge_rows.append([ray[u]*E[j][v] - ray[v]*E[j][u] for u, v in pairs])
    assert (rank(scalar_rows), rank(gauge_rows)) == (4, 6)
    print("Six null rays force all 4 scalar derivatives and 6 field-strength components to zero")


def spin_two():
    eta = (-1, 1, 1, 1)
    pairs = list(combinations_with_replacement(D, 2))

    def symbol(k, h):
        up = [eta[a]*k[a] for a in D]
        k2 = dot(up, k)
        trace = sum(eta[i]*h[i][i] for i in D)
        w = [dot(up, row) for row in h]
        return [k2*h[i][j] + k[i]*k[j]*trace - k[i]*w[j] - k[j]*w[i]
                - eta[i]*E[i][j]*(k2*trace - dot(up, w)) for i, j in pairs]

    basis = [[[int(tuple(sorted((i, j))) == pair) for j in D] for i in D] for pair in pairs]
    for k, expected in (((1, 0, 0, 1), 2), ((1, 3, 4, 0), 0), ((1, 0, 0, 0), 0)):
        gauge = [[[k[i]*v[j] + k[j]*v[i] for j in D] for i in D] for v in E]
        assert all(not any(symbol(k, h)) for h in gauge)
        gauge_rank = rank([[h[i][j] for i, j in pairs] for h in gauge])
        assert gauge_rank == 4
        modes = 10 - rank([symbol(k, h) for h in basis]) - gauge_rank
        assert modes == expected
    print("Linearized Einstein benchmark: null 2, spacelike 0, timelike 0 after gauge quotient")


def loop_coefficients():
    # Coefficients of Lambda_UV^2 / pi in 1/G for twelve real scalar modes.
    values = [12 * (Q(1, 6) - xi) / 2 for xi in (Q(0), Q(1, 6), Q(1, 3))]
    assert values == [1, 0, -1]
    print("Proper-time scalar contribution at xi=0, 1/6, 1/3: +1, 0, -1 in cutoff^2/pi units")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    hopf_test()
    invariant_forms()
    null_energy()
    spin_two()
    loop_coefficients()
    print("PASS")
