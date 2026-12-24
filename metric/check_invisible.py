"""Exact differential-rank certificates for the local static vacuum construction.

Use even harmonic polynomials Re(x+t*y+s*z)^d with s^2=-(1+t^2).
Here Re means take the coefficient of 1 in the formal pair basis 1,s.
All measurements have rational rescalings, so full rank modulo a prime
certifies full rank over the rationals. No nonlinear metric is approximated.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt


M = 1000003
assert all(M % i for i in range(2, isqrt(M)+1))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


def segments(points):
    for p, q in combinations(points, 2):
        v = sub(q, p)
        if any(not any(cross(v, sub(x, p))) and dot(sub(x, p), sub(x, q)) < 0
               for x in points):
            continue
        a = next(w for w in ((1, 0, 0), (0, 1, 0)) if any(cross(v, w)))
        b = cross(v, a)
        yield p, q, b, cross(v, b)


def rank_test(points, maximum):
    assert all(z > 0 for x, y, z in points)
    intervals = list(segments(points))
    size = 9*len(points)+5*len(intervals)
    pivots = {}
    inv = [0]+[pow(i, -1, M) for i in range(1, maximum+3)]

    def insert(col):
        assert len(col) == size
        for i in range(size):
            v = col[i] % M
            if not v:
                continue
            if i not in pivots:
                factor = pow(v, -1, M)
                pivots[i] = [(x*factor) % M for x in col]
                return
            base = pivots[i]
            for j in range(i, size):
                col[j] = (col[j]-v*base[j]) % M

    for t in range(maximum+1):
        c = -1-t*t

        def times(a, b):
            return ((a[0]*b[0]+c*a[1]*b[1]) % M, (a[0]*b[1]+a[1]*b[0]) % M)

        def form(p):
            return ((p[0]+t*p[1]) % M, p[2] % M)

        terms = {}
        for p in points:
            powers = [(1, 0)]
            for _ in range(maximum):
                powers.append(times(powers[-1], form(p)))
            terms[p] = powers
        v = [(1, 0), (t, 0), (0, 1)]
        for d in range(t, maximum+1):
            col = []
            for p in points:
                h = terms[p]
                col.append(h[d][0])
                col += [d*times(z, h[max(0, d-1)])[0] for z in v]
                # xx, xy, xz, yy, yz. The omitted zz is fixed by harmonicity.
                col += [d*(d-1)*times(times(v[i], v[j]), h[max(0, d-2)])[0]
                        for i in range(3) for j in range(i, 3) if i != 2]

            for p, q, normal, second in intervals:
                # Bernstein polynomial integration on the normalized segment.
                # Drop the nonzero length and signed factors of two.
                h, k = terms[p], terms[q]
                col.append(inv[d+1]*sum(times(h[d-j], k[j])[0] for j in range(d+1)))
                for a in (normal, second):
                    deriv = [times(form(a), times(h[d-1-j], k[j]))[0] for j in range(d)]
                    col += [inv[d+1]*sum((d-j)*u for j, u in enumerate(deriv)),
                            inv[d+1]*sum((j+1)*u for j, u in enumerate(deriv))]
            insert(col)
        if len(pivots) == size:
            break
    assert len(pivots) == size, (len(pivots), size)
    print(f"{len(points)} sites, {len(intervals)} segments: rank {size}/{size} "
          f"using degree at most {maximum}")


def poisson():
    for i in range(9):
        for j in range(9):
            # A polynomial right inverse on x^i y^j via repeated integration.
            terms = {}
            x, y, coeff = i, j, F(1)
            while y >= 0:
                a = coeff/((x+1)*(x+2))
                terms[x+2, y] = a
                x, y, coeff = x+2, y-2, -a*y*(y-1)
            result = {}
            for (x, y), a in terms.items():
                for key, v in [((x-2, y), a*x*(x-1)), ((x, y-2), a*y*(y-1))]:
                    result[key] = result.get(key, 0)+v
            assert {k: v for k, v in result.items() if v} == {(i, j): 1}
    print("Planar polynomial right inverse: 81 exact Laplacians")


def screen_check():
    cases = 0
    for a, b, x, y, z in product(range(-2, 3), repeat=5):
        e = ((a, x, y), (x, b, z), (y, z, -a-b))
        screen_sum = sum((2*e[i][j] + (i == j)*e[k][k])**2
                         for i, j, k in product(range(3), repeat=3)
                         if i != k and j != k)
        assert screen_sum == 6*(a*a+b*b+(a+b)**2) + 8*(x*x+y*y+z*z)
        assert screen_sum >= 4*sum(dot(row, row) for row in e)
        cases += 1
    print(f"Three orthogonal screens: {cases} trace-free matrices")


if __name__ == '__main__':
    poisson()
    screen_check()
    rank_test([(0, 0, 1), (1, 0, 2), (0, 3, 2)], 15)
    rank_test([(0, 0, 1), (1, 0, 2), (0, 3, 2), (-1, -2, 4)], 18)
    rank_test([(0, 0, 1), (1, 0, 1), (2, 0, 1), (3, 0, 1)], 24)
    rank_test([(1, 1, 2), (-1, 1, 2), (-1, -1, 2), (1, -1, 2)], 19)
