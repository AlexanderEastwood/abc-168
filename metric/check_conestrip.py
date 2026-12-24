"""Exact optical identities for a rotating tidal profile. No PDE simulation."""
from fractions import Fraction as Q


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(c, a):
    return tuple(c * x for x in a)


def transpose(a):
    return (a[0], a[2], a[1], a[3])


def adj(a):
    return (a[3], -a[1], -a[2], a[0])


def trace(a):
    return a[0] + a[3]


def mul(a, b):
    return tuple(a[2*i] * b[j] + a[2*i+1] * b[2+j]
                 for i in range(2) for j in range(2))


zero = (0,) * 4
eye = (1, 0, 0, 1)


def product(p, q, n):
    """Coefficients through degree n, in order. Noncommutative."""
    out = []
    for k in range(n+1):
        value = zero
        for i in range(max(0, k+1-len(q)), min(k+1, len(p))):
            value = add(value, mul(p[i], q[k-i]))
        out.append(value)
    return out


def derivative(p):
    return [scale(i, p[i]) for i in range(1, len(p))]


def jacobi(s, n):
    d = [zero, eye]
    for i in range(n-1):
        value = zero
        for j in range(min(i+1, len(s))):
            value = add(value, mul(s[j], d[i-j]))
        d.append(scale(Q(-1, (i+1)*(i+2)), value))
    return d


def check(s, n):
    assert all(x == transpose(x) and trace(x) == 0 for x in s)
    assert mul(s[0], s[1]) != mul(s[1], s[0])
    d = jacobi(s, n+2)
    dp = derivative(d)
    dt = list(map(transpose, d))
    gamma = product(dt, d, n+1)
    chi = product(dt, dp, n)
    assert all(x == transpose(x) for x in chi)
    assert derivative(gamma) == [scale(2, x) for x in chi]
    assert gamma[:3] == [zero, zero, eye]
    assert d[4] == scale(Q(-1, 12), s[1])
    assert any(x != transpose(x) for x in d)

    # B = N / det D. Clear denominators in theta' + tr(B^2) = 0.
    adj_d = list(map(adj, d))
    det = product(d, adj_d, n+1)
    assert all(x == scale(x[0], eye) for x in det)
    num = product(dp, adj_d, n+1)
    assert all(x == transpose(x) for x in num)
    first = product(derivative(num), det, n)
    second = product(num, derivative(det), n)
    square = product(num, num, n)
    assert all(trace(x) - trace(y) + trace(z) == 0
               for x, y, z in zip(first, second, square))

    # gamma^-1 chi = D^-1 D' in angular bases, clearing denominators.
    left = product(list(map(adj, gamma)), chi, n)
    right = product(det, product(adj_d, dp, n), n)
    assert left == right
    # Inhomogeneous scalar conformal equation: det D starts at t^2.
    assert det[:3] == [zero, zero, eye]


if __name__ == "__main__":
    for p in (-3, 1, 5):
        check([(p, 0, 0, -p), (0, 2, 2, 0), (1, p, p, -1)], 20)
    print("3 noncommuting trace-free profiles, exact series through degree 20")
    print("Jacobi normalization, Wronskian, angular metric, shape operator: OK")
    print("Affine Raychaudhuri after clearing denominators: OK")
    print("Spacetime existence and vacuum extension rely on the proof.")
