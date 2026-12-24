"""Exact integers for the overlap projection, including the 512 labels."""
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Run without optimization.")


def chi(x):
    return (0, 1, 1, -1, 1, -1, -1)[x % 7]


def det(u, v):
    return u[0]*v[1]-u[1]*v[0]


directions = range(8)
rep = [(1, a) for a in range(7)]+[(0, 1)]
C = [[chi(det(u, v)) for v in rep] for u in rep]
C2 = [[sum(C[i][a]*C[a][j] for a in directions)
       for j in directions] for i in directions]
for i, j in product(directions, repeat=2):
    assert C[i][j] == -C[j][i]
    assert C2[i][j] == -7*int(i == j)
print("C is real skew-symmetric with square -7I and zero diagonal")


def signed(matrix, d):
    (a, b), (c, e) = matrix
    assert det(*matrix) == d
    op = []
    for u, v in rep:
        s, t = (a*u+b*v) % 7, (c*u+e*v) % 7
        line = t*pow(s, -1, 7) % 7 if s else 7
        scale = s or t
        assert tuple(scale*x % 7 for x in rep[line]) == (s, t)
        op.append((line, chi(scale)))
    assert len({j for j, sign in op}) == 8
    for i, j in product(directions, repeat=2):
        x, si = op[i]
        y, sj = op[j]
        assert si*sj*C[x][y] == chi(d)*C[i][j]
    return op


A = signed(((1, 0), (2, 1)), 1)
S = signed(((0, 1), (1, 0)), -1)
D = signed(((-1, 0), (0, 1)), -1)
assert all(A[t][1] == 1 for t in directions)
assert all(S[t][1] == (1 if t in (0, 1, 2, 4, 7) else -1) for t in directions)
assert all(D[t][1] == (1 if t == 7 else -1) for t in directions)
print("Signed direction permutations act on C with signs +1, -1, -1")

# Two-bit column masks, least significant bit first.
columns = (1, 2, 3)
rows = (5, 6)


def gram(selection):
    return tuple(sum((v >> a & 1)*(v >> b & 1) for v in selection) % 2
                 for a, b in product(range(2), repeat=2))


target = gram(columns)
assert target == (0, 1, 1, 0)
solutions = [mask for mask in range(8)
             if gram([v for i, v in enumerate(columns) if mask >> i & 1]) == target]
assert solutions == [7]
space = {0, rows[0], rows[1], rows[0] ^ rows[1]}
assert len(space) == 4 and all(bin(z).count("1") % 2 == 0 for z in space)
assert all(z ^ row in space for z in space for row in rows)
assert len(space)*4**3 == 256
print("Overlap matrix forces all three types, with four of eight sign sectors retained")

# The involution is (-i / (7 sqrt(7))) times C tensor C tensor C.
# Its square is -1/343 times the tensor cube of C^2.
labels = list(product(directions, repeat=3))
idx = range(3)


def signed_update(op, row, x):
    image = tuple(op[x[i]] if row >> i & 1 else (x[i], 1) for i in idx)
    return tuple(a for a, _ in image), prod(b for _, b in image)


def entry(x, y):
    return C[x[0]][y[0]]*C[x[1]][y[1]]*C[x[2]][y[2]]


updates = [{x: signed_update(op, row, x) for x in labels}
           for op, row in product((A, S, D), rows)]
for x in labels:
    assert entry(x, x) == 0  # The projector has diagonal 1/2 on every label.
    nonzero = 0
    for y in labels:
        e = entry(x, y)
        assert e == -entry(y, x)
        assert prod(C2[x[i]][y[i]] for i in idx) == -343*int(x == y)
        for action in updates:
            a, sa = action[x]
            b, sb = action[y]
            assert sa*sb*entry(a, b) == e
        assert abs(e) == int(all(x[i] != y[i] for i in idx))
        nonzero += int(e != 0)
    assert nonzero == 7**3
print("All 512 projections have squared norm 1/2 and span dimension 256")
print("All 6 requests preserve the projector, checked on every ordered label pair")
print("Each label overlaps 343 other labels, with squared inner product 1/343")


def parity(mask):
    return bin(mask).count("1") % 2


# Verify the support and trace counts for every selection of distinct
# nonzero binary columns through three controls. A tensor sign sector
# contributes one eigenvalue 1 and three nonidentity powers per type.
cases = 0
for m in range(1, 4):
    controls = range(1 << m)
    for J in range(1 << ((1 << m)-1)):
        selected = [v for v in controls if v and (J >> (v-1)) & 1]
        patterns = {y: sum(parity(y & v) << i for i, v in enumerate(selected))
                    for y in controls}
        sectors = set(patterns.values())
        kernel = {y for y in controls if patterns[y] == 0}
        total = 0
        for T in range(1 << len(selected)):
            stabilizer = {y for y in controls if patterns[y] & T == 0}
            restricted = {z & T for z in sectors}
            multiplicity = len(stabilizer)//len(kernel)
            assert len(restricted)*multiplicity == len(sectors)
            assert all(sum((z & T) == a for z in sectors) == multiplicity
                       for a in restricted)
            # Indicator of the kernel times multiplicity is the trace
            # of the regular representation of the quotient.
            for char in controls:
                count = multiplicity*sum((-1)**parity(y & char) for y in kernel)
                assert count in (0, len(stabilizer))
            total += 3**bin(T).count("1")*len(restricted)*multiplicity
            cases += 1
        assert total == 4**len(selected)*len(sectors)
assert cases == 3+27+2187
print("Support sizes and character counts verified on", cases, "selection/support pairs")
