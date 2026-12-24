"""Exact checks for rays.md. Python 3.9+, standard library."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_geometry import BLOCK, projected, rank
from check_local import FLAG, curvature, determinant, rows_for, unpack


def scaled(x, a):
    return [[a*z for z in r] for r in x]


def add(x, y):
    return [[a+b for a, b in zip(r, s)] for r, s in zip(x, y)]


def mul(x, y):
    return [[sum(a*b for a, b in zip(r, c)) for c in zip(*y)] for r in x]


def bracket(x, y):
    return add(mul(x, y), scaled(mul(y, x), -1))


def tr(x):
    return sum(r[i] for i, r in enumerate(x))


def diag(a):
    return [[v*int(i == j) for j in range(5)] for i, v in enumerate(a)]


def integer(x):
    assert x.imag == 0 and x.real == int(x.real) and abs(x.real) < 2**40
    return int(x.real)


def instantaneous():
    for c in (0, 1):
        blocks = [rows_for(x, c) for x in FLAG]
        t = sum(blocks, [])
        assert rank(blocks[0]) == 12 and rank(t) == 35+c
        assert determinant(t) == c*2276133803016192
        print(f"First axis, c={c}: stack {35+c}, longitudinal 12, transverse {23+c}")
    # A nonaxial orthogonal frame with rows of length 3.
    frame = [(1, 2, 2), (2, 1, -2), (-2, 2, -1)]
    assert abs(determinant(frame)) == 27
    assert mul(frame, list(zip(*frame))) == [[9,0,0],[0,9,0],[0,0,9]]
    vectors = [tuple(sum(a*b for a, b in zip(row, col)) for col in zip(*FLAG))
               for row in frame]
    t = [r for v in vectors for r in rows_for(v, 1)]
    assert determinant(t) == 3**36 * 2276133803016192
    print("Scaled nonaxial frame gives the same determinant after normalization")


def singular():
    # Original law with the first two spatial tangents and X_0=X_3=0.
    a, b = (rows_for(v, 0) for v in FLAG[:2])
    zero = [(0,)*36 for _ in range(12)]
    assert rank(a+b) == 24
    for longitudinal, u, v, expected in ((zero, a, b, 24), (a, b, zero, 12)):
        assert rank(longitudinal+u+v)-rank(longitudinal) == expected
    # The next integer bound is independent of a particular curvature law.
    for s in range(37):
        for r in range(min(12, s)+1):
            assert min(s-r, 2*r) <= (2*s)//3
    assert max(min(35-r, 2*r) for r in range(13)) == 23
    print("Singular example: 24 on the third axis, 12 on the first")
    print("Any stack of rank <= 35: at most 23 in maximum longitudinal rank directions")


def derivative():
    # The first axis at g0 has dr(X)=0 and df(X)=-1.
    # All test vectors have dr(V)=0. The central phase therefore
    # vanishes in L_X(V) and its derivative never pairs with iW.
    x = FLAG[0]
    assert x[0] == -1 and x[3] == 0
    h, y = unpack(x)
    a = [[h[i][j] if max(i, j) < 2 else 0 for j in range(5)] for i in range(5)]
    c = [[h[i][j] if min(i, j) >= 2 else 0 for j in range(5)] for i in range(5)]
    assert tr(a) == tr(c) == 0
    square = mul(c, c)
    tests = [a, c, add(scaled(square, 3), diag([0, 0]+[-tr(square)]*3))]
    zero = diag([0]*5)
    matrix = []
    for w in tests:
        assert tr(w) == 0 and bracket(w, add(a, c)) == zero
        row = []
        for v in tests:
            assert bracket(w, v) == zero
            # Commuting with the block part eliminates the projected
            # commutator. Verify L_X(v)=0 directly for both laws.
            assert projected(v, h) == (0,)*12
            coords = [integer(v[i][i]) for i in (0, 2, 3)]+[0]
            for i, j in BLOCK:
                coords.extend([integer(v[i][j].real), integer(v[i][j].imag)])
            coords += [0]*24
            assert unpack(coords) == (v, zero)
            assert curvature(coords, x, 0) == curvature(coords, x, 1) == [0]*12
            # Twice the component derivatives of a parallel perturbation.
            dh = scaled(bracket(y, v), -3j)
            dy = scaled(bracket(h, v), 1j)
            db = add(bracket(dy, y), scaled(bracket(dh, h), -1))
            direct = integer(-1j*tr(mul(w, db)))
            compact = integer(2*tr(mul(bracket(w, h), bracket(v, y))))
            assert direct == 2*compact
            row.append(compact)
        matrix.append(row)
    assert matrix == [[12,32,60], [32,-12,-36], [60,-36,792]]
    assert determinant(matrix) == -1035648
    print("Projected derivative matrix", matrix)
    print("Determinant", determinant(matrix), "=> at most 21 amplitudes at this test")


if __name__ == "__main__":
    instantaneous()
    singular()
    derivative()
    print("PASS")
