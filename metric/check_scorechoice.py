"""Exact finite examples and certificates for scorechoice.md. Python 3.9+."""
from fractions import Fraction as F
from itertools import combinations, permutations, product


AXES = range(3)
PAIRS = tuple(combinations(AXES, 2))
CELLS = tuple(product(AXES, repeat=2))


def commutant_dimension():
    """Solve H(O tensor O) = (O tensor O)H over the rationals."""
    generators = [
        ((-1, 0, 0), (0, 1, 0), (0, 0, 1)),
        ((0, 1, 0), (1, 0, 0), (0, 0, 1)),
        ((0, 0, 1), (1, 0, 0), (0, 1, 0)),
        ((F(3, 5), -F(4, 5), 0), (F(4, 5), F(3, 5), 0), (0, 0, 1)),
    ]
    pivots = {}
    for o in generators:
        assert all(sum(o[i][k]*o[j][k] for k in AXES) == (i == j)
                   for i, j in CELLS)
        m = [[o[i][k]*o[j][l] for k, l in CELLS] for i, j in CELLS]
        for i, j in product(range(9), repeat=2):
            row = [F(0)] * 81
            for k in range(9):
                row[9*i+k] += m[k][j]
                row[9*k+j] -= m[i][k]
            for k in range(81):
                if not row[k]:
                    continue
                if k not in pivots:
                    pivots[k] = [x/row[k] for x in row]
                    break
                row = [x-row[k]*y for x, y in zip(row, pivots[k])]
    return 81-len(pivots)


def calibration():
    assert commutant_dimension() == 3
    shift = lambda i: (i+1) % 3
    p = [[int(i == shift(j)) for j in AXES] for i in AXES]
    assert all(p[i][i] == 0 for i in AXES)
    assert sum(p[i][j]*p[j][i] for i, j in CELLS) == 0
    for sign in (1, -1):
        assert sum(F((p[i][j]+sign*p[j][i])**2, 4)
                   for i, j in CELLS) == F(3, 2)
    encode = lambda i, j: (i, (i+j) % 3)
    assert {encode(*x) for x in CELLS} == set(CELLS)
    for i, j in CELLS:
        x, y = encode(i, j)
        assert encode(shift(i), j) == (shift(x), shift(y))
    bounds = []
    for k in (1, 2, 3):
        # B = projector/k. The squared norm and trace survive a rotation.
        norm2 = sum(F(i < k, k)**2 for i in AXES)
        s = (3*norm2-1)/5
        r = s/2
        assert r == (F(3, k)-1)/10
        bounds.append(r)
    assert bounds == [F(1, 5), F(1, 20), 0]
    print("Commutant dimension 3. Shift sectors equal. Encoding checked on 9 labels.")
    print("Sharp reference bounds (k = 1,2,3):", *bounds)


def test_columns():
    # Two corrected Kraus matrices. Store real and imaginary parts in
    # separate integer arrays. Both have a common denominator of five.
    deltas = set()
    count = 0
    for roots in ((1, 1, 1), (4, 2, 1), (3, 3, 0), (1, 0, 0)):
        for perm, phases in product(permutations(AXES), product(range(4), repeat=3)):
            parts = [[[0]*3 for _ in AXES] for _ in range(4)]
            for i in AXES:
                parts[0][i][i] = 3*roots[i]
                sign = 1 if phases[i] < 2 else -1
                parts[2+phases[i] % 2][perm[i]][i] = sign*4*roots[i]
            # Each column of each Kraus has distinct row support.
            assert all(sum(mat[j][i]**2 for mat in parts for j in AXES)
                       == 25*roots[i]**2 for i in AXES)
            assert all(all(mat[k][i]*mat[k][j] == 0
                           for i, j in PAIRS for k in AXES) for mat in parts)
            g = 25*sum(roots)**2-sum(sum(mat[i][i] for i in AXES)**2
                                      for mat in parts)
            twice_a = sum((mat[i][j]-mat[j][i])**2
                          for i, j in PAIRS for mat in parts)
            assert g >= twice_a
            deltas.add((g, twice_a))
            count += 1
    assert any(g == a and a > 0 for g, a in deltas)
    print("Column inequality checked on", count, "complex Kraus lists.")
    return deltas


def certify_open_region(u, v, roots):
    """Check the optimizer via its squares, including irrational amplitudes."""
    d, m = u/3, (u-v)/2
    kappa = m/d-1
    x, y, w = roots
    total = x+y
    assert 0 < w < kappa*total < min(x, y)
    t = (m*total/x, m*total/y, m/kappa)
    assert d*sum(1/q for q in t) == 1
    assert all(m*(1/t[i]+1/t[j]) <= 1 for i, j in PAIRS)
    z = w/(kappa*total)
    diagonal = (z*x, z*y, w)
    skew = (x, y, 0)  # multiply by sqrt(1-z**2)
    assert all(diagonal[i]**2+(1-z**2)*skew[i]**2 == roots[i]**2
               for i in AXES)
    upper = sum(t[i]*roots[i]**2 for i in AXES)
    lower = d*sum(diagonal)**2+m*(1-z**2)*sum(skew)**2
    assert upper == lower == m*(total**2+w**2/kappa)
    assert upper-d*sum(roots)**2 == d*(kappa*total-w)**2/kappa > 0
    if x != y:
        return
    norm2 = sum(q*q for q in roots)
    b = tuple(q*q/norm2 for q in roots)
    g = [sum(roots)/q for q in roots]
    assert sum(1/q for q in g) == 1
    R = 1/sum(1/q**2 for q in g)
    gp = [R-q for q in g]
    assert R == sum(roots)**2/norm2
    assert sum(gp[i]/g[i]**2 for i in AXES) == 0
    assert all(gp[i]+g[i]-R == 0 for i in AXES)
    defect = t[2]-upper/norm2  # K_3 is locally constant
    assert defect == m*(1/kappa-2)*(b[0]+b[1]) > 0
    return defect


def test_shape_threshold(u, v, kappa):
    d, m = u/3, (u-v)/2
    for x, y in ((F(1), F(1)), (F(5), F(1))):
        total = x+y
        for w in (kappa*total/2, kappa*total, y):
            if w > y:
                continue
            roots = (x, y, w)
            t = [d*sum(roots)/q for q in roots]
            assert d*sum(1/q for q in t) == 1
            assert all(m*(1/t[i]+1/t[j]) <= 1 for i, j in PAIRS) == (
                w >= kappa*total)
            polar = d*sum(roots)**2
            assert sum(t[i]*roots[i]**2 for i in AXES) == polar
            if w < kappa*total:
                z = w/(kappa*total)
                witness = d*(z*total+w)**2+m*(1-z**2)*total**2
                assert witness-polar == d*(kappa*total-w)**2/kappa > 0


def verify_grid(deltas):
    n_polar = n_compete = n_endpoint = 0
    for s, a in product([F(i, 12) for i in range(12)],
                        [F(i, 12) for i in range(13)]):
        u, v, r = 1-s, 1-a, (s+a)/2
        assert (3*r <= 1+2*s) == (v >= u/3)
        assert (r == r*r) == (s == a == 0)
        assert r > F(1, 3) or v >= u/3
        if v >= u/3:
            for g, twice_a in deltas:
                assert u*g/3+(v-u)*twice_a/2 >= 0
            n_polar += 1
            continue
        assert min(2*u/3, (u+v)/2)/3 == (u+v)/6 > 2*v/3
        if v > 0:
            kappa = (u-3*v)/(2*u)
            test_shape_threshold(u, v, kappa)
            certify_open_region(u, v, (F(1), F(1), kappa))
            certify_open_region(u, v, (F(1), F(1, 2)+kappa, kappa))
            n_compete += 1
        else:
            e = (F(4), F(5), F(6))
            entries = {(i, j): (e[i]+e[j]-e[3-i-j])/2 for i, j in PAIRS}
            assert all(x > 0 for x in entries.values())
            assert all(sum(x for pair, x in entries.items() if i in pair) == e[i]
                       for i in AXES)
            n_endpoint += 1
    print("Calibration grid: polar", n_polar, "competing", n_compete,
          "blind to antisymmetric errors", n_endpoint)
    defect = certify_open_region(F(1), F(1, 4), (F(8), F(8), F(1)))
    print("At s=0, a=3/4, b=(64,64,1)/129: square-root residual 0, K_3 residual",
          defect)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization so assertions are active.")
    calibration()
    verify_grid(test_columns())
