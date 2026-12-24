"""Construct quartics that defeat all eight choices on the rotated meridian.

Everything is exact over the rationals or pairs a + b*sqrt(tau).
"""
from fractions import Fraction as F
from itertools import combinations
from random import Random

C, S = F(5, 13), F(12, 13)


def inner(q, d):
    a, b, c = q
    u, v, w = d
    return (a*w+c*u)/2 - b*v/(4*C*C)


def value(q, t):
    return (q[0]*t+q[1])*t+q[2]


def intersect(d, e):
    x = (d[2]-e[2])/(e[1]-d[1])
    return x, -d[1]*x-d[2]


def solve(slopes):
    t = tuple(map(F, slopes))
    assert len(t) == 8 and t[0] > 0 and all(a < b for a, b in zip(t, t[1:]))
    for alt in (False, True):
        pairs = [(0, 5), (2, 6), (3 if alt else 4, 7)]
        d = [(F(1), -t[i]-t[j], t[i]*t[j]) for i, j in pairs]
        p = [intersect(d[i-2], d[i-1]) for i in range(3)]
        if p[0] != p[1]:
            break
    assert len(set(p)) == 3
    norms = [inner(w, w) for w in d]
    assert all(n < 0 for n in norms)
    opp = [y + w[1]*x + w[2] for (x, y), w in zip(p, d)]
    assert opp[0]*opp[1] < 0 and opp[1]*opp[2] < 0
    spare, match = (4, 0) if alt else (3, 1)
    scale = [F(1), value(d[0], t[1])/value(d[1], t[1])]
    scale.append(scale[match]*value(d[match], t[spare])/value(d[2], t[spare]))
    weights = [abs(a*n/o) for a, n, o in zip(scale, norms, opp)]
    x, y = [sum(a*b for a, b in zip(col, weights))/sum(weights) for col in zip(*p)]
    q = (F(1), -2*C*C*x, y)
    tau = inner(q, q)
    assert tau > 0
    quad = [q]
    for w, n in zip(d, norms):
        factor = -2*inner(q, w)/n
        quad.append(tuple(a+factor*b for a, b in zip(q, w)))
    assert len(set(quad)) == 4
    assert all(inner(v, v) == tau and v[0] > 0 for v in quad)
    assert all(value(q, t[l]) == value(quad[k+1], t[l])
               for k, pair in enumerate(pairs) for l in pair)
    assert value(quad[1], t[1]) == value(quad[2], t[1])
    assert value(quad[match+1], t[spare]) == value(quad[3], t[spare])
    return alt, quad, tau


def verify_candidates(slopes):
    alt, quad, tau = solve(slopes)
    # The actual upper-half-plane root has coordinates (x, y*sqrt(tau)).
    roots = [(-b/(2*C*a), 1/a) for a, b, _ in quad]
    assert len(set(roots)) == 4 and all(y > 0 for x, y in roots)

    def intensities(re, im):
        vals = [(F(1), F(0))]
        for x, y in roots:
            norm = (re-x)**2 + im**2 + tau*y*y
            cross = 2*im*y
            vals = [(a*norm + tau*b*h, b*norm + a*h)
                    for a, b in vals for h in (cross, -cross)]
        return vals

    # Distinct monic quartics agree on the entire initial meridian.
    for t in range(-4, 5):
        assert len(set(intensities(F(t), F(0)))) == 1
    for t in slopes:
        assert len(set(intensities(C*t, S*t))) < 16
    if tuple(slopes) == tuple(range(1, 9)):
        assert tau*(2*28811)**2 == 96415591311
        assert tuple(28811*t for t in quad[0]) == (28811, F(-616625, 13), 968594)
        assert [28811*(q[0]-1) for q in quad[1:]] == [250, -200, 150]
        assert len(set(intensities(C*9, S*9))) == 16
    # Each pair has at most six positive exceptional slopes. Try a
    # search on a grid larger than the union bound.
    assert any(len(set(intensities(C*j, S*j))) == 16 for j in range(1, 722))
    return alt


def projected_test(points):
    # The folded sample position is (x, |z|^2), above the parabola.
    points = [(F(x), F(y)) for x, y in points]
    assert all(y > x*x for x, y in points)

    def line(i, j):
        x, y = points[i]
        u, v = points[j]
        return u-x, y-v, x*v-y*u

    def side(p, d):
        return d[0]*p[1]+d[1]*p[0]+d[2]

    def intersection(d, e):
        det = d[1]*e[0]-d[0]*e[1]
        return ((d[0]*e[2]-d[2]*e[0])/det, (d[2]*e[1]-d[1]*e[2])/det)

    def bil(a, b):
        return (a[0]*b[2]+b[0]*a[2])/2-a[1]*b[1]/4

    for alt in (False, True):
        d = [line(0, 5), line(2, 6), line(3 if alt else 4, 7)]
        p = [intersection(d[i-2], d[i-1]) for i in range(3)]
        if p[0] != p[1]:
            break
    assert len(set(p)) == 3
    assert all(y > x*x for x, y in p)
    norms = [bil(w, w) for w in d]
    opp = [side(pt, w) for pt, w in zip(p, d)]
    assert opp[0]*opp[1] < 0 and opp[1]*opp[2] < 0
    spare, match = (4, 0) if alt else (3, 1)
    scale = [F(1), side(points[1], d[0])/side(points[1], d[1])]
    scale.append(scale[match]*side(points[spare], d[match])/side(points[spare], d[2]))
    weights = [abs(a*n/o) for a, n, o in zip(scale, norms, opp)]
    x, y = [sum(a*b for a, b in zip(col, weights))/sum(weights) for col in zip(*p)]
    q = (F(1), -2*x, y)
    quad = [q]
    for w, n in zip(d, norms):
        factor = -2*bil(q, w)/n
        quad.append(tuple(a+factor*b for a, b in zip(q, w)))
    assert len(set(quad)) == 4
    assert all(bil(v, v) == bil(q, q) > 0 and v[0] > 0 for v in quad)
    assert all(len({side(pt, v) for v in quad}) < 4 for pt in points)


if __name__ == '__main__':
    from math import comb
    m = 2**60
    assert 6**9*comb(72*m+8, 8) < (m+1)**9
    assert 720**9*9*m < 2**150
    print("Rational menu dimension and grid inequalities passed")
    octagon = [(-1, 20), (1, 20), (3, 21), (4, 23),
               (3, 25), (1, 26), (-1, 26), (-3, 24)]
    for j in range(8):
        projected_test(octagon[j:]+octagon[:j])
    print("Convex octagon: all eight cyclic index shifts")
    counts = [0, 0]
    for menu in combinations(range(1, 14), 8):
        alt, _, _ = solve(menu)
        counts[alt] += 1
    print("Eight-entry menus from 1..13, arrangements I and II:", *counts)
    concurrent = [(1, 2, 3, 4, 5, F(33, 5), 7, 9), (1, 2, 3, 4, 5, 9, 11, 21)]
    assert verify_candidates(concurrent[0])
    rng = Random(4031)
    menus = [tuple(range(1, 9)), tuple(F(3**j, 7) for j in range(8)), *concurrent]
    menus += [sorted(rng.sample(range(1, 1000), 8)) for _ in range(30)]
    for menu in menus:
        verify_candidates(menu)
    print(f"All 16 conjugate splittings checked on {len(menus)} menus")
