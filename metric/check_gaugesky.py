"""Exact finite tests for gaugesky.md. Standard library only."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from random import Random


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def cross(u, v):
    return tuple(u[i]*v[j] - u[j]*v[i] for i, j in [(1, 2), (2, 0), (0, 1)])


def transpose(A):
    return list(zip(*A))


def mul(A, B):
    return [[dot(u, v) for v in transpose(B)] for u in A]


def diag(n, a):
    return [[a * (i == j) for j in range(n)] for i in range(n)]


def rank(rows):
    pivots = {}
    for row in rows:
        r = list(map(Q, row))
        for i, x in enumerate(r):
            if x and i not in pivots:
                pivots[i] = [y / x for y in r]
                break
            if x:
                r[:] = [y - x*z for y, z in zip(r, pivots[i])]
    return len(pivots)


pairs = [(0, 1), (0, 2), (0, 3), (2, 3), (3, 1), (1, 2)]
J = diag(6, 1)[3:] + diag(6, 1)[:3]


def wedge(x, y):
    return [x[i]*y[j] - x[j]*y[i] for i, j in pairs]


def evaluation(u, v):
    return [u[i]*v[j] + (i != j)*u[j]*v[i]
            for i, j in combinations_with_replacement(range(6), 2)]


def tomography():
    steps = [(2, *x) for x in product((-1, 0, 1), repeat=3)]
    assert all(dot(x[1:], x[1:]) < x[0]**2 for x in steps)
    simple = [wedge(x, y) for x, y in combinations(steps, 2)]
    assert all(dot(b[:3], b[3:]) == 0 for b in simple)
    rows = [evaluation(b, b) for b in simple]
    assert rank(rows) == 20
    b = wedge((2, 0, 0, 0), (2, 1, 0, 0))
    c = wedge((2, 0, 1, 0), (2, 0, 0, 1))
    assert dot(b, c[3:]+c[:3]) == 2
    assert rank(rows + [evaluation(b, c)]) == 21
    print("351 timelike pairs give rank 20. One mixed comparison gives rank 21.")


def bianchi(F):
    # The columns map basis gauge potentials to [a,F] in three-form coordinates.
    columns = []
    for j, r in product(range(3), range(4)):
        col = [[0]*4 for i in range(3)]
        for m, (u, v) in enumerate(pairs):
            if r in (u, v):
                continue
            missing = 6 - (r + u + v)
            # The component is indexed by the omitted coordinate, with
            # remaining coordinates in ascending order.
            sign = (-1)**((r > u) + (r > v) + (u > v))
            value = cross(diag(3, 1)[j], [row[m] for row in F])
            for i in range(3):
                col[i][missing] += sign*value[i]
        columns.append([x for row in col for x in row])
    assert rank(columns) == 12


def partners():
    random = Random(168)
    for _ in range(40):
        # Unimodular changes of coordinates by elementary shears.
        L = diag(4, 1)
        for _ in range(8):
            i, j = random.sample(range(4), 2)
            t = random.choice([-2, -1, 1, 2])
            L[i] = [x + t*y for x, y in zip(L[i], L[j])]
        W = [wedge(L[i], L[j]) for i, j in pairs]
        assert mul(mul(W, J), transpose(W)) == J
        E, D = random.randint(1, 6), random.randint(1, 6)
        tau = 2*E*D
        grams = []
        for s in (1, -1):
            F = mul([a+b for a, b in zip(diag(3, s*E), diag(3, D))], W)
            assert mul(mul(F, J), transpose(F)) == diag(3, s*tau)
            G = mul(transpose(F), F)
            assert rank(G) == 3
            grams.append(G)
            bianchi(mul([[1, 1, 0], [0, 2, 1], [0, 0, -3]], F))
        H, K = grams
        assert all(H[i][j]-K[i][j] == tau*J[i][j]
                   for i, j in product(range(6), repeat=2))
        # Recover the common area form independently from q.
        q = mul(mul(transpose(L), [diag(4, Q(E*E, D))[0], *diag(4, D)[1:]]), L)
        for i, (a, b) in enumerate(pairs):
            for j, (c, d) in enumerate(pairs):
                area = q[a][c]*q[b][d] - q[a][d]*q[b][c]
                assert 2*area == H[i][j] + K[i][j]
    print("80 definite non-scalar triples give Bianchi map rank 12.")
    print("40 transformed pairs match the partner formula and inferred area metric.")


def quaternion(p, q):
    a, u = p
    b, v = q
    return a*b-dot(u, v), tuple(a*y + b*x + z for x, y, z in zip(u, v, cross(u, v)))


def coefficient(vectors):
    # Rational unit quaternions with t=h^2. Use a common scalar denominator
    # (constant term 1), multiplying unselected factors by that denominator.
    zero = (0, 0, 0)
    one = (1, zero)
    k = len(vectors)
    total = [Q(0)]*(2*k+1)
    for mask in product((0, 1), repeat=k):
        factors = []
        for use, v in zip(mask, vectors):
            s = Q(dot(v, v), 16)
            factors.append([one, (0, tuple(Q(use*x, 2) for x in v)),
                            ((1-2*use)*s, zero)])
        for powers in product(range(3), repeat=k):
            value = one
            for f, degree in zip(factors, powers):
                value = quaternion(f[degree], value)
            total[sum(powers)] += (-1)**(k-sum(mask))*value[0]
    order = max(k, 2)
    assert not any(total[:order])
    return total[order]


def interference():
    for u, v, w in [
            ((1, 0, 0), (0, 1, 0), (0, 0, 1)),
            ((1, 2, -3), (4, 1, 5), (-1, 3, 1)),
            ((1, 2, -3), (4, 1, 5), (1, 2, -3))]:
        assert -8*coefficient([u]) == dot(u, u)
        assert -4*coefficient([u, v]) == dot(u, v)
        assert 8*coefficient([u, v, w]) == dot(cross(u, v), w)
    print("Exact quaternion series recover squared norm, mixed product and signed determinant.")


if __name__ == "__main__":
    tomography()
    partners()
    interference()
