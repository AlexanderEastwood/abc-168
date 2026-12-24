"""Exact regular flag for the comparison rule in local.md, Python 3.9+."""
from fractions import Fraction
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_geometry import hermitian, projected, rank, unit, zero_jet, basis


def unpack(x):
    # Coordinates: four traceless diagonals, then BLOCK, MIXED for H,
    # then MIXED for Y. Diagonal #3 (zero based) measures relative size.
    assert len(x) == 36
    a, b, c, d = x[:4]
    diagonal = (a+3*d, -a+3*d, b-2*d, c-2*d, -b-c-2*d)
    z = [x[i]+1j*x[i+1] for i in range(4, 36, 2)]
    return hermitian(diagonal, z[:4], z[4:10]), hermitian(mixed=z[10:])


def curvature(v, w, strength):
    h, y = unpack(v)
    k, z = unpack(w)
    p, q = projected(y, z), projected(h, k)
    out = [x-y for x, y in zip(p, q)]
    # At g0, df = dx0 and dr = dx3.
    area = v[0]*w[3]-v[3]*w[0]
    for i, factor in enumerate((3, 3, -2, -2)):
        out[i] += strength*factor*area
    return out


def rows_for(v, strength):
    return list(zip(*(curvature(v, unit(36, j), strength) for j in range(36))))


FLAG = (
    (-1,1,0,0, -1,-1,1,1,-1,-1,1,0, 1,1,-1,-1,-1,-1,0,-1,1,1,1,1,
     1,-1,0,-1,1,1,1,-1,0,-1,-1,1),
    (0,-1,-1,0, -1,0,-1,0,-1,0,-1,1, 0,1,0,-1,1,-1,0,-1,-1,1,-1,-1,
     0,0,1,1,1,0,0,-1,-1,-1,1,-1),
    (1,0,0,0, 1,0,0,-1,-1,1,1,0, 1,1,-1,-1,1,-1,-1,0,1,1,-1,1,
     0,0,0,1,1,1,-1,-1,-1,-1,-1,-1)
)


def determinant(rows):
    """Fraction-free elimination including row swaps."""
    a = [list(row) for row in rows]
    denominator = sign = 1
    for j in range(len(a)-1):
        k = next((i for i in range(j, len(a)) if a[i][j]), None)
        if k is None:
            return 0
        if k != j:
            a[k], a[j] = a[j], a[k]
            sign = -sign
        for i in range(j+1, len(a)):
            for c in range(j+1, len(a)):
                numerator = a[j][j]*a[i][c]-a[i][j]*a[j][c]
                a[i][c], remainder = divmod(numerator, denominator)
                assert remainder == 0
        denominator = a[j][j]
    return sign*a[-1][-1]


def test():
    # A zero-curvature pair giving full successive ranks for three axes.
    H, Y = zero_jet()
    hs, ys = basis()
    assert projected(H[0], H[1]) == projected(Y[0], Y[1])
    rows = []
    ranks = []
    for j in (0, 1):
        columns = [[-x for x in projected(H[j], h)] for h in hs]
        columns += [projected(Y[j], y) for y in ys]
        rows.extend(zip(*columns))
        ranks.append(rank(rows))
    assert ranks == [12, 24]
    print('Original law, zero pair, successive ranks mod 101', ranks)
    for j in range(36):
        h, _ = unpack(unit(36, j))
        dm, dn = -8*h[0][0], -2*h[1][1]
        logdet = Fraction(dm, 4)+dn
        df = -Fraction(dm+dn, 6) + Fraction(5, 12)*logdet
        dr = -logdet/12
        assert (df, dr) == (int(j == 0), int(j == 3))
    for strength, expected in ((0, [12,24,35]), (1, [12,24,36])):
        rows = []
        ranks = []
        for v in FLAG:
            rows.extend(rows_for(v, strength))
            ranks.append(rank(rows))
            assert curvature(v, v, strength) == [0]*12
        assert ranks == expected
        if not strength:
            assert all(row[3] == 0 for row in rows)
        print('Phase coefficient', strength, 'successive ranks mod 101', ranks)
    for columns in ((0,1,2,3,4,6,7,8,11,12,13,14), range(24), range(36)):
        value = determinant([[row[i] for i in columns] for row in rows[:len(columns)]])
        assert value
        print('Exact minor of size', len(columns), value)
    assert value == 2276133803016192
    for i, j in ((0, 1), (0, 2), (1, 2)):
        data = curvature(FLAG[i], FLAG[j], 1)
        assert data == curvature(FLAG[i], FLAG[j], 0)
        print(f'F{i+1}{j+1}', data)
    print('PASS')


if __name__ == '__main__':
    test()
