"""Exact left-invariant metric, curvature, angular and zero-field tests."""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random


def table(n, entries):
    c = [[[0]*n for _ in range(n)] for _ in range(n)]
    for i, j, k, val in entries:
        c[i][j][k] = val
        c[j][i][k] = -val
    return c


def matrix(n, fn):
    return [[fn(i, j) for j in range(n)] for i in range(n)]


def dot(x, y):
    return sum(u*v for u, v in zip(x, y))


def contract(x, y):
    return sum(dot(u, v) for u, v in zip(x, y))


def trace(x):
    return sum(row[i] for i, row in enumerate(x))


def connection(c, eps, u):
    # Frame g=e^(2u)*diag(eps). The gradient one-form has constant entries.
    n = len(c)
    r = range(n)
    assert all(dot(u, c[i][j]) == 0 for i, j in product(r, repeat=2))

    def gamma(i, j, k):
        a = c[i][j][k]*eps[k] - c[j][k][i]*eps[i] + c[k][i][j]*eps[j]
        return (F(a*eps[k], 2) + (j == k)*u[i] + (i == k)*u[j]
                - (i == j)*eps[i]*eps[k]*u[k])

    g = [[[gamma(i, j, k) for k in r] for j in r] for i in r]

    def curv(i, j, k, l):
        return sum(g[j][k][p]*g[i][p][l] - g[i][k][p]*g[j][p][l]
                   - c[i][j][p]*g[p][k][l] for p in r)

    rc = matrix(n, lambda j, k: sum(curv(i, j, k, i) for i in r))
    return g, rc, curv


def verify(c, omega, du):
    n = len(c)
    r = range(n)
    g, ric, curvature = connection(c, [1]*n, [0]*n)

    def partial(i, b):
        return matrix(n, lambda j, k: -sum(g[i][j][l]*b[l][k] +
                                           g[i][k][l]*b[j][l] for l in r))

    dw = [partial(i, omega) for i in r]
    assert all(dw[i][j][k]+dw[j][k][i]+dw[k][i][j] == 0
               for i, j, k in product(r, repeat=3))
    k = matrix(n, lambda i, j: dot(omega[i], omega[j]))
    q = trace(k)
    div = [sum(partial(i, k)[i][j] for i in r) for j in r]
    divdiv = -sum(dot(g[i][i], div) for i in r)
    j0 = [sum(dw[j][i][j] for j in r) for i in r]
    assert div == [-dot(row, j0) for row in omega]
    mixed = [j0[i]+(n-1)*dot(omega[i], du) for i in r]
    assert dot(mixed, mixed) == (dot(j0, j0)+2*(n-1)*dot(div, du)
                                 + (n-1)**2 * dot(du, [dot(row, du) for row in k]))

    # Independent spacetime connection in the horizontal frame followed by T.
    spacetime = [[c[i][j]+[omega[i][j]] for j in r]+[[0]*(n+1)] for i in r]
    spacetime.append([[0]*(n+1) for _ in range(n+1)])
    _, full, _ = connection(spacetime, [1]*n+[-1], du+[0])
    hess = matrix(n, lambda i, j: -dot(g[i][j], du))
    scale = trace(hess)+(n-1)*dot(du, du)
    assert full[n][n] == F(q, 4)+scale
    for i, j in product(r, repeat=2):
        assert full[n][i] == full[i][n] == mixed[i]/2
        assert full[i][j] == (ric[i][j]+F(k[i][j], 2)
                               -(n-1)*(hess[i][j]-du[i]*du[j])-(i == j)*scale)

    # Exact directional polynomial, extended homogeneously from the sphere.
    def bend(v):
        y = [dot(row, v) for row in omega]
        z1 = [sum(v[h]*dot(dw[h][i], v) for h in r if v[h]) for i in r]
        br = sum(y[i]*v[j]*v[l]*y[s]*curvature(i, j, l, s)
                 for i in r if y[i] for j in r if v[j] for l in r if v[l]
                 for s in r if y[s])
        return dot(z1, z1)-3*br

    axes = [[int(i == j) for i in r] for j in r]
    # n(n+2) times the spherical average of the quartic polynomial.
    pure = [bend(v) for v in axes]
    avg = 3*sum(pure)
    for i, j in combinations(r, 2):
        both = sum(bend([x+a*y for x, y in zip(axes[i], axes[j])]) for a in (-1, 1))
        avg += F(both, 2) - pure[i] - pure[j]

    rr = sum(omega[i][j]*omega[h][l]*curvature(i, j, l, h)
             for i, j in product(r, repeat=2) if omega[i][j]
             for h, l in product(r, repeat=2) if omega[h][l])
    m = sum(contract(w, w) for w in dw)
    assert avg == dot(j0, j0)+F(3, 2)*m-3*contract(ric, k)-F(9, 2)*rr
    # q constant in this frame. Other contractions need not be constant tensors.
    assert 4*dot(j0, j0)-3*rr == 3*divdiv+6*contract(ric, k)+avg
    if n == 3:
        schouten = matrix(n, lambda i, j: ric[i][j]-(i == j)*trace(ric)/4)
        assert rr == 4*contract(schouten, k)
    return k, mixed, bend


def examples():
    tests = 0
    for n in range(2, 7):
        for j in range(3):
            # Solvable group. e0 acts diagonally on the commuting directions.
            c = table(n, [(0, i, i, i+j) for i in range(1, n)])
            w = matrix(n, lambda i, l: (i == 0)*l - (l == 0)*i)
            verify(c, w, [F(j-1, 3)]+[0]*(n-1))
            tests += 1
    for j in range(1, 5):
        c = table(3, [(0, 1, 2, j), (1, 2, 0, j+1), (2, 0, 1, j+2)])
        w = [[0, 2, -1], [-2, 0, j], [1, -j, 0]]
        verify(c, w, [0]*3)
        tests += 1
    print("Exact stationary curvature and fourth moment checks:", tests)
    c = table(5, [(0, 1, 4, -1), (2, 3, 4, -1)])
    data = []
    for sign in (1, -1):
        w = [[0]*5 for _ in range(5)]
        w[0][1], w[1][0], w[2][3], w[3][2] = 1, -1, sign, -sign
        k, mixed, bend = verify(c, w, [0]*5)
        # Homogeneous degree four, so normalization of e1+e3 divides by four.
        data.append((k, mixed, bend([1, 0, 1, 0, 0])/4))
    assert data[0][0] == data[1][0]
    assert data[0][1] == [0, 0, 0, 0, 2] and data[1][1] == [0]*5
    assert (data[0][2], data[1][2]) == (F(5, 2), 0)
    print("Five-dimensional example: same K, mixed H along fifth axis 2 or 0")
    print("Directional D on (e1+e3)/sqrt(2): 5/2 or 0")


def flat_jets():
    """Linear two-forms from arbitrary quadratic potentials in flat space."""
    from math import isqrt
    rng = Random(168381)

    def pivot(mat):
        i = next(i for i, row in enumerate(mat) if row[i] > 0)
        scale = isqrt(int(mat[i][i]))
        assert scale*scale == mat[i][i]
        return [F(x, scale) for x in mat[i]]

    def invert(w, m):
        size = dot(w, w)
        prod = [dot(row, w) for row in m]
        return [p/size-F(dot(w, prod), 2*size**2)*z for p, z in zip(prod, w)]

    count = 0
    for n in range(2, 7):
        r = range(n)
        for _ in range(8):
            v = [[[rng.randint(-3, 3) for i in r] for j in r] for k in r]
            d = [[[v[j][i][l]+v[j][l][i]-v[i][j][l]-v[i][l][j]
                   for j in r] for i in r] for l in r]
            assert all(d[i][j][k]+d[j][k][i]+d[k][i][j] == 0
                       for i, j, k in product(r, repeat=3))
            j = [sum(d[i][a][i] for i in r) for a in r]
            dd = sum(dot(d[i][i], d[k][k])+dot(d[k][i], d[i][k])
                     for i, k in product(r, repeat=2))
            lap = 2*sum(contract(x, x) for x in d)
            assert dot(j, j) == dd-F(lap, 4)

            # Recover the whole first derivative at a zero in n=3 from
            # second derivatives of K only. Use the three cyclic entries.
            if n == 3:
                def second(i, k):
                    m = matrix(3, lambda a, b: dot(d[i][a], d[k][b]) +
                               dot(d[k][a], d[i][b]))
                    return matrix(3, lambda a, b: (a == b)*F(trace(m), 2)-m[a][b])
                i = next(i for i in r if trace(second(i, i)) > 0)
                w = pivot([[x/2 for x in row] for row in second(i, i)])
                b = [invert(w, second(i, l)) for l in r]
                true = [[d[l][1][2], d[l][2][0], d[l][0][1]] for l in r]
                assert b == true or b == [[-t for t in row] for row in true]
            count += 1
    print("Flat zero-field jet identities in dimensions 2 to 6:", count)


def gradient_checks():
    # In the plane beta=(x+x^2/2) dy. For travel to (r,0) the conserved
    # y-momentum p satisfies integral f(p-beta(x)) dx=0 with
    # f(t)=t/sqrt(1-t^2). Reflection gives S_y=0, and the endpoint
    # x-momentum gives 1-S_x^2=(p-beta(r))^2. This is a numerical check.
    from math import sqrt, tan
    for length in (0.08, 0.04, 0.02, 0.01):
        def beta(x):
            return x+x*x/2
        def f(z):
            return z/sqrt(1-z*z)
        lo, hi = 0, beta(length)
        steps = 80
        grid = [beta(length*i/steps) for i in range(steps+1)]
        for _ in range(52):
            mid = (lo+hi)/2
            val = sum((1 if i in (0, steps) else 2+2*(i % 2))*f(mid-b)
                      for i, b in enumerate(grid))
            if val < 0:
                lo = mid
            else:
                hi = mid
        defect = (mid-beta(length))**2
        c = (defect-length**2/4-length**3/3)/length**4
        assert abs(c-1/9) < length/10
        # On the unit sphere with unit area form, the radial primitive
        # has norm tan(r/2) and the antisymmetric distance is pure gauge
        # along the radial rays in this gauge by rotational symmetry.
        c_sphere = (tan(length/2)**2-length**2/4)/length**4
        assert abs(c_sphere-1/24) < length**2/100
    print("Directional gradient coefficient checks (numerical): variable plane, unit sphere")


def compact_test():
    # Flat torus, beta=b*sin(x)dy, weight w=1+e*cos(x). Integrands
    # have degree at most three, so their mean over four roots of unity
    # equals the exact periodic mean.
    tests = 0
    for b, e in product((F(1, 2), F(3, 4)), (F(-1, 3), F(0), F(2, 3))):
        lhs, rhs, weights, residual = 0, 0, 0, []
        for s, c in ((0, 1), (1, 0), (0, -1), (-1, 0)):
            w = 1+e*c
            wprime = -e*s
            q = 2*b*b*c*c
            h = b*(s-c*wprime/w)
            lhs += w*q/2
            rhs += w*b*s*h
            weights += w
            residual.append(abs(h)/2)
        assert lhs == rhs == 2*b*b
        assert max(residual) >= lhs/(2*weights)
        tests += 1
    print("Compact torus weighted identities:", tests)


if __name__ == '__main__':
    examples()
    flat_jets()
    gradient_checks()
    compact_test()
