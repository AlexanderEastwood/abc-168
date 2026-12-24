"""Rational tests of characteristic speeds for three paired beams. Python 3.9+."""
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'geometry'))
from check_beam import ID, ZERO, T, e, lin, mul, adj, bracket, block, norm2, trace
from check_geometry import basis
from check_local import determinant


def transpose(a):
    return list(map(list, zip(*a)))


def eliminate(a, inverse=False):
    n = len(a)
    rows = [list(map(F, row)) + ([F(i == j) for j in range(n)] if inverse else [])
            for i, row in enumerate(a)]
    start = 0
    for j in range(len(a[0])):
        p = next((i for i in range(start, n) if rows[i][j]), None)
        if p is None:
            continue
        rows[start], rows[p] = rows[p], rows[start]
        w = [v/rows[start][j] for v in rows[start]]
        for i in range(n):
            if i != start and rows[i][j]:
                rows[i] = [v-rows[i][j]*b for v, b in zip(rows[i], w)]
        rows[start] = w
        start += 1
    if inverse:
        assert start == n == len(a[0])
        return [r[n:] for r in rows]
    return start


def det(a):
    d = lcm(*(v.denominator for row in a for v in row))
    return F(determinant([[int(d*v) for v in row] for row in a]), d**len(a))


# The frame calculations use small exact integer and half-integer entries.
def dot(x, y):
    z = trace(mul(adj(x), y)).real
    assert z == int(z) and abs(z) < 10**10
    return int(z)


H, mixed = basis()
settings = H+[lin((1j, y)) for y in mixed]
gauge = [lin((1j, h)) for h in H[:12]]


def gram(items):
    return [[dot(x, y) for y in items] for x in items]


def contraction(x, scale=1):
    # Covariant output entries <Z, B(v, x)> = <Z, [x, v]>.
    assert block(x) == ZERO
    return transpose([[F(dot(z, bracket(x, v)), scale) for z in gauge]
                      for v in settings])


def add(*matrices):
    return [[sum(v) for v in zip(*r)] for r in zip(*matrices)]


def scale(c, a):
    return [[c*x for x in r] for r in a]


def moment_test(x, y, u, h1, h2, winv):
    # The denominator of Z/rho divides (1+rho)(1+4rho).
    v = gram(settings)
    energy = add(mul(transpose(x), winv, x), mul(transpose(y), winv, y))
    p = mul(eliminate(v, True), energy)
    p2 = mul(p, p)
    assert mul(p2, p) == add(scale(5, p2), scale(-4, p))
    assert trace(p) == 20 and trace(p2) == 44
    assert dot(h1, h2) == 0
    l = [contraction(u, 2100), contraction(h1), contraction(h2, 1073)]
    assert all(mul(t, p) == [[0]*36 for _ in range(12)] for t in l[1:])
    # Nine points on the circle, enough for trigonometric degree 4.
    circle = [(F(1-k*k,1+k*k), F(2*k,1+k*k)) for k in range(-4,5)]
    assert len(set(circle)) == 9 and all(a*a+b*b == 1 for a,b in circle)
    def reflect(q):
        signs = (1,-1,1,-1,1)
        return [[s*t*z.conjugate() for t,z in zip(signs,row)]
                for s,row in zip(signs,q)]
    for q, sign in [(T,1),(lin((1j,T)),-1),(u,-1),(h1,-1),(h2,1)]:
        assert reflect(q) == lin((sign,q))

    def check_slice(rho, tilt):
        inv = eliminate(add(v, scale(rho, energy)), True)
        terms = [add(l[0], scale(tilt,x)), l[1], l[2]]
        z = [[mul(left, inv, transpose(right), winv) for right in terms] for left in terms]
        # Work with Z/rho. Relative to H2 the difference of these matrices
        # is independent of rho, so the difference of second moments only
        # needs one copy of the degree-two denominator.
        def at(a, b):
            factors = [1,a,b]
            return add(*(scale(s*t,z[i][j]) for i,s in enumerate(factors)
                         for j,t in enumerate(factors)))
        base = at(0, 1)
        if not tilt:
            assert trace(base) == F(5*(7900*rho**2+13187*rho+2911),
                                    144*(1+rho)*(1+4*rho))
        for a,b in circle:
            cur = at(a,b)
            assert trace(cur) == trace(base)
            gap = 7*a*(rho+3)/(6*(rho+1))
            gap -= 32*tilt*(1-b)*(3*rho+1)/((rho+1)*(4*rho+1))
            assert trace(mul(base,base))-trace(mul(cur,cur)) == gap
    for ratio in [1,2,3]:
        for tilt in [0,1]:
            check_slice(ratio, tilt)
    print("Continuous family: cubic identity, axial reflection, 9 points x 3 ratios x 2 slices")


def main():
    # Event b=0, b'=1, y=0 and exp(xT)=R/5. Use 84M.
    m = lin((280, e(1,4)), (-140j, e(1,5)), (-280, e(2,3)),
            (-105j, e(5,3)), (300j, e(1,3)))
    r = lin((5, ID), (4, T), (2, mul(T,T)))
    assert mul(adj(r), r) == lin((25, ID))
    c = mul(adj(r), m, r)
    u = lin((1, c), (-3750j, T), (-1, block(c)))  # 2100 X_u
    x, y = contraction(T), contraction(lin((1j, T)))
    assert [eliminate(a) for a in [x, y, x+y]] == [7, 7, 14]
    winv = eliminate(gram(gauge), True)
    a = add(gram(settings), mul(transpose(x), winv, x), mul(transpose(y), winv, y))
    ainv = eliminate(a, True)
    print("rank Lx, Ly, stack: 7 7 14")
    h1 = lin((1, e(4,5)), (1, e(5,4)))
    h2 = lin((-975, e(4,4)), (975, e(5,5)), (448j, e(4,5)), (-448j, e(5,4)))
    # Entries are ten times the lambda cut points.
    tests = [
        ("M", ZERO, 1, 25, F(10271,144), None, 2,
         [0,5,20,30,35,41,45,50,78,80,90,120,150]),
        ("M+H1", h1, 1, 26, F(11999,144), F(1765209977,2073600), 2,
         [0,10,20,32,40,48,50,60,90,95,110,150,170]),
        ("M+H2", h2, 1073, 25, F(11999,144), F(1770048377,2073600), 3,
         [0,6,10,20,30,50,70,85,90,110,120,130,160])]
    moments = []
    for name, h, d, rank, first, second, below, cuts in tests:
        assert h == adj(h) and trace(h) == 0 and bracket(h, T) == ZERO
        assert norm2(h) == (0 if name == 'M' else 2*d*d)
        assert dot(h, u) == 0
        l = contraction(lin((d, u), (2100, h)), 2100*d)
        assert eliminate(l) == 12 and eliminate(x+y+l) == rank
        # Only the last column can depend on the transverse components.
        cols = [0,1,2,5,6,7,8,10,13,21,25,20 if name == 'M+H1' else 15]
        assert all(row[j] == 0 for row in x+y for j in cols[:-1])
        minors = [det([[row[j] for j in cols] for row in matrix])
                  for matrix in [l, add(l, x), add(l, y)]]
        assert minors[0] and len(set(minors)) == 1
        print(name, "all-angle minor", minors[0])
        z = mul(l, ainv, transpose(l), winv)
        assert trace(z) == first
        moments.append(trace(mul(z, z)))
        if second:
            assert moments[-1] == second
        assert len(cuts) == 13 and cuts[0] == 0 and cuts == sorted(set(cuts))
        for i, cut in enumerate(cuts):
            f = det([[F(cut*(j == k), 10)-v for j, v in enumerate(row)]
                     for k, row in enumerate(z)])
            assert (-1)**i*f > 0
        assert cuts[below] == 20
        print(name, "stack", rank, "tr Z", first, "tr Z^2", moments[-1])
        print("12 isolated roots, shifted axial signs (-,+):", below, 12-below)
    assert moments[-1]-moments[-2] == F(7,3)
    print("Matched beams: second moment gap 7/3")
    moment_test(x, y, u, h1, h2, winv)
    print("PASS")


if __name__ == '__main__':
    main()
