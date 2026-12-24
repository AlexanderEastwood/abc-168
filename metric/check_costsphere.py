"""Exact checks for three-station costs on a sphere. Run with Python 3."""
from fractions import Fraction as Q
from itertools import combinations, product

vertices = range(5)
edges = list(combinations(vertices, 2))
triples = list(combinations(vertices, 3))


def read(d):
    return {t: sum(d[e] for e in combinations(t, 2)) / Q(2) for t in triples}


def coefficient(e, t):
    return Q(-1 if len(set(e) & set(t)) == 1 else 2, 3)


def recover(cost):
    return {e: sum(coefficient(e, t)*cost[t] for t in triples) for e in edges}


def unit_gram_positive(d, n):
    # Sufficient positive-definiteness test for these examples.
    assert all(value > 0 for value in d.values())
    for i in range(n):
        assert sum(abs(1 - value**2 / Q(2)) for e, value in d.items() if i in e) < 1


def inversion():
    for edge in edges:
        d = {e: int(e == edge) for e in edges}
        assert recover(read(d)) == d
        assert sum(abs(coefficient(edge, t)) for t in triples) == Q(14, 3)
    for triple in triples:
        cost = {t: int(t == triple) for t in triples}
        assert read(recover(cost)) == cost

    # A rational configuration near an orthonormal basis.
    base = {e: Q(7, 5) for e in edges}
    unit_gram_positive(base, 5)
    eta = Q(1, 100)
    for e in edges:
        costs = {t: v + (eta if coefficient(e, t) > 0 else -eta)
                 for t, v in read(base).items()}
        d = recover(costs)
        unit_gram_positive(d, 5)
        assert read(d) == costs
        assert d[e] - base[e] == Q(14, 3)*eta
    print("Five stations: both inverses on 10 basis vectors each, sharp error factor 14/3.")

    d = {e: base[e] for e in combinations(range(4), 2)}
    for e in [(0, 1), (2, 3)]:
        d[e] += eta
    for e in [(0, 2), (1, 3)]:
        d[e] -= eta
    unit_gram_positive(d, 4)
    for t in combinations(range(4), 3):
        assert sum(d[e] for e in combinations(t, 2)) == 2*read(base)[t]
    assert d[0, 1] != base[0, 1]
    print("Four stations: equal readings, unequal distances, both sphere Gram matrices positive.")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def squared(x, y):
    delta = sub(x, y)
    return dot(delta, delta)


basis = [tuple(Q(i == j) for i in vertices) for j in vertices]
points = basis + [tuple(Q(a, 5) for a in (3, 4, 0, 0, 0)),
                  tuple(Q(a, 2) for a in (-1, 1, 1, 1, 0)),
                  tuple(Q(a, 2) for a in (-1, -1, -1, -1, 0))]
points += [tuple(-a for a in x) for x in points]


def saturation():
    # In the flat note's Euclidean control family take L=1 and D=2a.
    # The squared mean edge bound dominates r^2 without taking square roots.
    checked = 0
    for tri in combinations(points, 3):
        norm_sum = sum(sum(c)**2 for c in zip(*tri))
        s = [squared(x, y)/4 for x, y in combinations(tri, 2)]
        assert sum(s)/3 == Q(3, 4)-norm_sum/12
        for a in (Q(1, 10), Q(1, 2), Q(9, 10), Q(1)):
            d2 = [4*w*(1-(1-a*a)*w) for w in s]
            bound = norm_sum/18 + (1-a*a)/4 + sum(d2)/9
            assert bound <= 1
            assert (bound == 1) == (a == 1 and norm_sum == 0)
            checked += 1
    print(f"One-reading bound: {checked} triples with calibration parameters, including equality.")


def seven():
    # Matrix with common off-diagonal b acts by 1-b on zero-sum vectors
    # and 1+(n-1)b on constants.
    b = 1 - Q(12, 5)/2
    assert 1-b == Q(6, 5)
    assert 1+5*b == 0
    assert 1+6*b < 0
    # Differences from vertex zero for seven equal-distance points have
    # Gram matrix 6/5 times (identity + all ones), positive in rank six.
    assert Q(12, 5)/2 > 0
    print("Equal distances: six fit a unit four-sphere, seven require affine dimension six.")

    # Five anchors e_i have affine hyperplane sum(x_i)=1.
    for x in points:
        assert dot(x, x) == 1
        y = tuple(a + Q(2, 5)*(1-sum(x)) for a in x)
        assert all(squared(x, p) == squared(y, p) for p in basis)
        assert dot(y, y)-1 == Q(4, 5)*(1-sum(x))
        assert (dot(y, y) == 1) == (y == x)
    print(f"Five-anchor reflection: unique unit candidate on {len(points)} test vectors.")


def tensor(x, n):
    # Row-major order, so the first five entries are P^(n-1)(x^tensor n).
    result = (Q(1),)
    for _ in range(n):
        result = tuple(a*b for a, b in product(result, x))
    return result


def anisotropy():
    alpha, beta = Q(1, 5), Q(1, 150)
    assert Q(1, 3) - (alpha+beta)/2 - beta > 0
    features = {x: tuple(tensor(x, n) for n in (1, 2, 3)) for x in points}
    for x, y in combinations(points, 2):
        a, b, c = (sub(i, j) for i, j in zip(features[x], features[y]))
        value = ((dot(a, a)+dot(b, b)+dot(c, c))/3
                 + alpha*dot(a, b[:5]) + beta*dot(a, c[:5])
                 + beta*dot(b[:5], b[:5]) - beta*a[0]**2)
        t, s = dot(x, y), x[0]+y[0]
        assert value == 2 - Q(2, 3)*(t+t**2+t**3) + (1-t)*(alpha*s+beta*s**2)
        if t == Q(-1, 2):
            assert value == (Q(3, 2)+s/10)**2

    for sign in (1, -1):
        tri = [tuple(sign*a for a in points[i]) for i in (0, 6, 7)]
        assert all(dot(x, y) == Q(-1, 2) for x, y in combinations(tri, 2))
        d = [Q(3, 2)+(x[0]+y[0])/10 for x, y in combinations(tri, 2)]
        assert d[0] == Q(30+sign, 20) and sum(d)/2 == Q(9, 4)
        print(f"Orientation {sign:+}: first pair {d[0]}, sharing cost {sum(d)/2}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization to enable assertions.")
    saturation()
    inversion()
    seven()
    anisotropy()
