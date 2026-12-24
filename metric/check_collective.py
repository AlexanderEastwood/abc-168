"""Finite certificates for collective recovery, using rational arithmetic."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(x, y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))


def char(k, c):
    """Normalized symmetric character for relative cosine c."""
    a, b = F(0), F(1)
    for _ in range(k):
        a, b = b, 2*c*b-a
    return b/(k+1)


def witness(c):
    k = 1
    while char(k, c) > 0:
        k += 1
    if char(k, c) == 0:
        return k, F(1)
    assert k >= 2 and char(k-2, c) > 0
    weight = char(k-2, c)/(char(k-2, c)-char(k, c))
    return k, weight


def trace(block, c):
    k, w = block
    assert 0 <= w <= 1
    return w*char(k, c) + ((1-w)*char(k-2, c) if k > 1 else 0)


def finite():
    e = F(3, 5)
    t = F(4, 5)
    rotations = [(1, 0, 0, 0), (e, t, 0, 0), (e, 0, t, 0)]
    assert all(dot(q, q) == 1 for q in rotations)
    assert any(cross(rotations[1][1:], rotations[2][1:]))
    cosines = {abs(dot(x, y)) for x, y in combinations(rotations, 2)}
    assert cosines == {e, e*e}
    b1, b2 = witness(e), witness(e*e)
    assert b1[0] == 3 and b2[0] == 2
    for i, j in product(range(3), repeat=2):
        c = dot(rotations[i], rotations[j])
        for sign in (-1, 1):
            assert trace(b1, sign*c)*trace(b2, sign*c) == (i == j)*sign
    for c in [F(n, 100) for n in range(100)]:
        block = witness(c)
        assert trace(block, c) == trace(block, -c) == 0
        assert trace(block, F(1)) == 1
    print("Three rotations, 5-spin invariant witness: block lengths 3 + 2")
    print("Symmetric weights:", b1[1], b2[1])
    print("100 rational relative cosines: character cancellation checked")


from fractions import Fraction as F


def char(n, c):
    p, q = F(0), F(1)
    for _ in range(n):
        p, q = q, 2*c*q-p
    return q/(n+1)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


if __name__ == "__main__":
    cosines = [F(3,5),F(9,25)]
# Insert in finite() after the existing section.
    weights = [F(k,139264) for k in (78125,48825,12314)]
    assert sum(weights) == 1 and all(w > 0 for w in weights)
    for c in cosines:
        assert dot(weights,[char(j,c) for j in (4,2,0)]) == 0
    assert len({-c*c/(1-c*c) for c in cosines}) == 2
    print("No record, fair three-way example: four-spin mixture works, cubic fails")


# Tetrahedral directions with the common 1/sqrt(3) removed.
tetra = tuple((i, j, i*j) for i, j in product((-1, 1), repeat=2))


def compression():
    """Pauli-word coefficients of compressed diagonal observables.

    On words of degree m scale the coefficient by sqrt(3)**m, removing
    all radicals from the effects. For the first moment, divide the
    entire observable by sqrt(3) before applying the same scaling.
    """
    for n in range(1, 4):
        sites = list(product(tetra, repeat=n))
        means = [tuple(F(sum(a), n) for a in zip(*site)) for site in sites]
        for word in product(range(4), repeat=n):
            degree = sum(bool(w) for w in word)
            coeffs = []
            for site in sites:
                factor = F(1, 4**n)
                for w, d in zip(word, site):
                    if w:
                        factor *= d[w-1]
                coeffs.append(factor)
            assert sum(coeffs) == (degree == 0)
            radial = F(0)
            for a in range(3):
                first = dot(coeffs, (x[a] for x in means))
                second = dot(coeffs, (3*x[a]*x[a] for x in means))
                assert first == (F(1, n) if degree == word.count(a+1) == 1 else 0)
                # J_a^2 + 2/n has identity coefficient 3/n.
                # Each pair coefficient is 2/n^2 before the factor of 3.
                assert second == (F(3, n) if not degree else
                                  F(6, n*n) if degree == word.count(a+1) == 2
                                  else 0)
                radial += second
            assert radial == dot(coeffs, (3*dot(x, x) for x in means))
    print("Tetrahedral isometry: all 84 Pauli words on 1, 2, 3 sites")


def clock():
    edges = [tuple(i-j for i, j in zip(x, y)) for x, y in combinations(tetra, 2)]
    assert all(any(cross(a, b)) for a, b in combinations(edges, 2))
    # This grid includes an interpolating set for the quadratic coefficients.
    for a in product(range(-2, 3), repeat=3):
        v = [cross(a, d) for d in tetra]
        assert all(sum(c) == 0 for c in zip(*v))
        for i, j in product(range(3), repeat=2):
            assert sum(w[i]*w[j] for w in v) == 4*((i == j)*dot(a, a)-a[i]*a[j])
        merged = Counter(v)
        parallel = any(not any(cross(a, d)) for d in edges)
        assert max(merged.values()) == (4 if not any(a) else 2 if parallel else 1)
    v = [cross((0, 0, 1), d) for d in tetra]
    assert set(v) == {(i, j, 0) for i, j in product((-1, 1), repeat=2)}
    print("125 gradients: tetrahedral covariance, merged classes and square axes")


def square():
    # Check the cotangent expansion against sine and cosine coefficients.
    q = [F(-1), F(1, 3)]
    for m in range(2, 41):
        q.append(sum(q[i]*q[m-i] for i in range(1, m))/(2*m+1))
    assert all(c > 0 for c in q[1:])
    for m in range(41):
        s = [F((-1)**i, factorial(2*i+1)) for i in range(m+1)]
        assert dot(reversed(q[:m+1]), s) == F((-1)**(m+1), factorial(2*m))
        r = [(4**i-2)*q[i] for i in range(m+1)]
        assert dot(reversed(r), (4**i*c for i, c in enumerate(s))) == (m == 0)
    # The odd-power coefficient array has nonnegative two-row minors.
    count = 0
    for m, k in combinations(range(1, 41), 2):
        for i, j in combinations(range(1, k+1, 2), 2):
            assert comb(m, i)*comb(k, j) >= comb(m, j)*comb(k, i)
            count += 1
    # Single split with A=B and unequal coordinates.
    p, q = F(2, 5), F(2, 3)
    assert (1-p)/p+(1-q)/q == 2
    a, b, d = p*q, (p+q)/2-p*q, (1-p)*(1-q)
    assert a == b > d and a+2*b+d == 1
    print("Square: 41 series coefficients,", count, "binomial minors, crossing", a)


if __name__ == '__main__':
    finite()
    compression()
    clock()
    square()
