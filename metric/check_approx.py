"""Exact finite checks for the free auxiliary dimension and relation tests."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from random import Random

if not __debug__:
    raise RuntimeError("Run without optimization.")


def weight(x):
    return bin(x).count("1")


def dot(x, y):
    return weight(x & y) % 2


def span(rows):
    elements = {0}
    for row in rows:
        elements |= {x ^ row for x in elements}
    return elements


def coordinates(rows):
    """Greedily build coordinates on C / radical using pairings."""
    def image(x):
        return sum(dot(x, y) << i for i, y in enumerate(rows))

    basis, label = [], {0: 0}
    for x in rows:
        key = image(x)
        if key not in label:
            bit = 1 << len(basis)
            basis.append(x)
            label.update({u ^ key: v ^ bit for u, v in label.items()})
    assert len(span([image(x) for x in rows])) == 1 << len(basis)
    for u in span(rows):
        b = sum(dot(u, t) << i for i, t in enumerate(basis))
        for v in span(rows):
            a = label[image(v)]
            assert dot(b, a) == dot(u, v)
            for z in range(1 << len(basis)):
                # The phase and translation commute up to the desired sign.
                assert dot(z, a) ^ dot(z ^ b, a) == dot(u, v)


for masks in product(range(16), repeat=3):
    coordinates(masks)
print("Coset coordinates and Pauli cancellation: 4,096 incidence matrices")


def boundary(r, t):
    return r*t - 2*sum(weight(i) for i in range(t))


for r in range(1, 5):
    H = 1 << r
    edges = [(x, x ^ (1 << i)) for x in range(H) for i in range(r)
             if not (x & (1 << i))]
    best = [r*H] * (H+1)
    for mask in range(1 << H):
        t = weight(mask)
        size = sum(((mask >> x) ^ (mask >> y)) & 1 for x, y in edges)
        best[t] = min(best[t], size)
    assert best == [boundary(r, t) for t in range(H+1)]
    for x, y in product(range(H+1), repeat=2):
        assert best[x] + best[y] >= best[(x+y) % H]
print("Exact edge minima and modular subadditivity: all cubes of ranks 1 to 4")


def off_label_counts(labels, perms, shifts):
    # D times the sum of all wrong-bit probabilities for permutation matrices.
    return sum(weight(labels[x] ^ labels[perm[x]] ^ shift)
               for perm, shift in zip(perms, shifts) for x in range(len(labels)))


for r in range(1, 8):
    H = 1 << r
    shifts = [1 << j for j in range(r)]
    for s in range(H):
        # One complete block and a possibly incomplete last block.
        labels = list(range(H)) + list(range(s))
        D = len(labels)
        z = [[x ^ b if x ^ b < D else x for x in range(D)] for b in shifts]
        assert all(p[p[x]] == x for p in z for x in range(D))
        if weight(s) <= 1:
            assert all(p[q[x]] == q[p[x]] for p in z for q in z for x in range(D))
        assert off_label_counts(labels, z, shifts) == boundary(r, s)
print("Sharp mixed-test constructions: all remainders for ranks 1 to 7")

# Signed permutation matrices as signed one-based images of their columns.
def scale(u, c):
    return tuple(c*x for x in u)


def mul(u, v):
    return tuple(u[x-1] if x > 0 else -u[-x-1] for x in v)


def norm2(u, v):
    return sum(0 if x == y else 4 if x == -y else 2 for x, y in zip(u, v))


def overlap(frame, other, D):
    """Squared unnormalized Frobenius norm of V*W, before division by N^2."""
    acc = [0] * (D*D)
    for a, b in zip(frame, other):
        inv = [0] * D
        for i, x in enumerate(a):
            inv[abs(x)-1] = i
        for j, y in enumerate(b):
            i = inv[abs(y)-1]
            acc[i*D+j] += 1 if a[i] == y else -1
    return sum(x*x for x in acc)


def test_projection(r, D, U, K):
    m, H = 2*r, 1 << r
    N = 1 << m
    I = tuple(range(1, D+1))
    c = [row << r for row in K] + [0]*r
    frame = [I]
    for a in U:
        frame += [mul(x, a) for x in frame]

    def move(i, f):
        return [scale(f[g ^ (1 << i)], (-1)**dot(c[i], g)) for g in range(N)]

    assert overlap(frame, frame, D) == D*N*N
    bound, observed, peak = Q(0), Q(0), 0
    for i in range(m):
        shifted = move(i, frame)
        assert move(i, shifted) == frame
        for j in range(i+1, m):
            assert move(i, move(j, frame)) == [
                scale(x, (-1)**dot(c[i], 1 << j)) for x in move(j, shifted)]
        errors = [norm2(mul(U[i], U[i]), I)] + [
            norm2(mul(U[i], U[j]), scale(mul(U[j], U[i]), (-1)**dot(c[i], 1 << j)))
            for j in range(i+1, m)]
        peak = max(peak, *errors)
        # Round each square root upward by less than 2^-40, using integers.
        scaled = [isqrt(t << 80) for t in errors]
        up = sum(z + int(z*z < (t << 80)) for z, t in zip(scaled, errors))
        e2 = (Q(up*up, 1 << 80) + sum(errors))/4
        bound += e2/2
        direct = Q(sum(norm2(a, mul(b, U[i])) for a, b in zip(shifted, frame)), N)
        projected = D - Q(overlap(frame, shifted, D), N*N)
        assert 0 <= projected <= direct <= e2
        observed += projected/2

    # tr(Q^2) = tr(PQ) by orthogonal projection onto the commutant.
    orbit = [frame]
    for i in range(m):
        orbit += [move(i, f) for f in orbit]
    loss = D - Q(sum(overlap(frame, f, D) for f in orbit), N**3)
    s = D % H
    uniform = Q(m*(m+1)*(m+2)*peak, 24)
    assert Q(s*(H-s), H) <= loss <= observed <= bound
    assert observed <= uniform
    if peak == 0:
        assert s == 0 and loss == 0


rng = Random(39271)
for r in (1, 2, 3):
    H = 1 << r
    for trial in range(16):
        K = [1 << i for i in range(r)]
        for _ in range(5*r):
            i, j = rng.randrange(r), rng.randrange(r)
            if i != j:
                K[i] ^= K[j]
        D = rng.randrange(1, H+4)
        U = [tuple(x*rng.choice((-1, 1)) for x in rng.sample(range(1, D+1), D))
             for _ in range(2*r)]
        test_projection(r, D, U, K)
        if trial < 2:
            # Exact Pauli representation and the same plus a scalar block.
            extra = (H+1,) if trial else ()
            U = [tuple((-1)**dot(x, row)*(x+1) for x in range(H)) + extra for row in K]
            U += [tuple((x ^ (1 << j))+1 for x in range(H)) + extra for j in range(r)]
            test_projection(r, H+trial, U, K)
print("Projection, trace loss and all-row bounds: 54 signed permutation systems")


# Direct arithmetic for the three-dimensional example. Each basis index
# contains one bit per radical, in order sqrt(2), i and t=sqrt(2 sqrt(2)-2).
def number(value, index=0):
    return tuple(Q(value if i == index else 0) for i in range(8))


def plus(*terms):
    return tuple(map(sum, zip(*terms)))


def conjugate(a):
    return tuple(-x if i & 2 else x for i, x in enumerate(a))


def times(a, b):
    result = [Q(0)]*8
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if not x or not y:
                continue
            repeated = i & j
            coeff = x*y*(2 if repeated & 1 else 1)*(-1 if repeated & 2 else 1)
            k = i ^ j
            if repeated & 4:
                result[k] -= 2*coeff
                result[k ^ 1] += (4 if k & 1 else 2)*coeff
            else:
                result[k] += coeff
    return tuple(result)


def mm(A, B):
    return [[plus(*(times(x, y) for x, y in zip(row, col))) for col in zip(*B)]
            for row in A]


def adj(A):
    return [[conjugate(x) for x in row] for row in zip(*A)]


def msum(A, B):
    return [[plus(x, y) for x, y in zip(u, v)] for u, v in zip(A, B)]


zero, one, neg = number(0), number(1), number(-1)
a = plus(number(Q(1, 2), 1), number(Q(1, 2), 3))
u, t = plus(number(1, 1), neg), number(1, 4)
X = [[a, zero, zero], [zero, neg, zero], [zero, zero, conjugate(a)]]
Z = [[zero, t, u], [zero, times(neg, u), t], [one, zero, zero]]
Id = [[one if i == j else zero for j in range(3)] for i in range(3)]
minus_Id = [[conjugate(times(neg, v)) for v in row] for row in Id]
assert mm(adj(X), X) == mm(adj(Z), Z) == Id
for defect in (msum(mm(X, X), minus_Id), msum(mm(Z, Z), minus_Id),
               msum(mm(X, Z), mm(Z, X))):
    gram = mm(adj(defect), defect)
    assert mm(gram, gram) == msum(gram, gram)
    assert plus(*(gram[i][i] for i in range(3))) == number(4)
print("Odd-dimensional example: all three squared singular spectra are (2,2,0)")
