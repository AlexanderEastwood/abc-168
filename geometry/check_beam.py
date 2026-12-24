"""Verify the detector wave on all five levels. Python 3.9+, standard library."""
import cmath
from math import cos, exp, pi, sin, sqrt
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_geometry import rank


def e(i, j):
    return [[int((a+1, b+1) == (i, j)) for b in range(5)] for a in range(5)]


def diag(d):
    return [[x*int(i == j) for j in range(5)] for i, x in enumerate(d)]


def lin(*terms):
    return [[sum(a*m[i][j] for a, m in terms) for j in range(5)] for i in range(5)]


def mul(a, b, *rest):
    c = [[sum(u*v for u, v in zip(r, col)) for col in zip(*b)] for r in a]
    return mul(c, *rest) if rest else c


def adj(a):
    return [[z.conjugate() for z in col] for col in zip(*a)]


def bracket(a, b):
    return lin((1, mul(a, b)), (-1, mul(b, a)))


def norm2(a):
    return sum(z.real**2+z.imag**2 for r in a for z in r)


def trace(a):
    return sum(r[i] for i, r in enumerate(a))


def block(a):
    return [[(a[i][j]-a[j][i].conjugate())/2 if (i < 2) == (j < 2) else 0
             for j in range(5)] for i in range(5)]


def J(i, j):
    return lin((1, e(i, j)), (-1, e(j, i)))


def imag(i, j):
    return lin((1j, e(i, j)), (1j, e(j, i)))


def near(a, b):
    assert norm2(lin((1, a), (-1, b))) < 1e-23


ID = diag([1]*5)
ZERO = diag([0]*5)
T = J(1, 3)
p = (-1+1/sqrt(5))/2
d = [p, -4*p-2, p, p+1, p+1]
P = diag(d)
A = J(3, 4)
B = lin((1, imag(3, 4)), (1, J(3, 5)))
N = lin((2, e(3, 4)), (2j, e(1, 4)), (2, e(1, 5)))


def frame():
    assert mul(N, N) == ZERO
    assert block(T) == block(P) == ZERO
    assert norm2(T) == 2 and abs(norm2(P)-2) < 1e-14 and abs(trace(P)) < 1e-14
    for a in (T, P):
        for b in (T, P, adj(T), adj(P)):
            assert bracket(a, b) == ZERO
    # G = I + f N with f' = m. Direct matrix products for the
    # frame and its three independent derivatives, before projection.
    for f, m, s, t in [(0,1,0,0), (2,-3,.7,-.2), (-1,4,-.3,1.3), (1,0,0,2)]:
        g0 = lin((1, ID), (f, N))
        inv0 = lin((1, ID), (-f, N))
        r = lin((1, ID), (sin(t), T), (1-cos(t), mul(T, T)))
        u = diag([exp(s*z) for z in d])
        inv = mul(diag([exp(-s*z) for z in d]), adj(r), inv0)
        g = mul(g0, r, u)
        near(mul(inv, g), ID)
        h = mul(adj(inv), inv)
        for i in range(2):
            for j in range(2):
                assert abs(h[i][j]-int(i == j)*exp(-2*s*d[i])) < 1e-12
        near(mul(inv, g0, mul(T, r), u), T)
        near(mul(inv, g, P), P)
        theta = mul(inv, lin((m, N)), r, u)
        phi = lin((m*exp(s)*cos(t), A), (m*exp(s)*sin(t), B))
        near(block(theta), phi)
        horizontal = lin((1, theta), (-1, phi))
        assert abs(norm2(horizontal)-m*m*exp(2*s)*(9+cos(2*t))) < 1e-10
        assert abs(trace(mul(adj(horizontal), T))) < 1e-12
        assert abs(trace(mul(adj(horizontal), P))) < 1e-12
        angular = lin((-m*exp(s)*sin(t), A), (m*exp(s)*cos(t), B))
        assert abs(norm2(angular)+norm2(phi)-6*m*m*exp(2*s)) < 1e-10
    print("Five-level frame, exact-phase condition and stress coefficients checked")
    # For e^s cos(t), e^s sin(t), differentiation in the angular
    # direction has this coefficient matrix, radial differentiation I.
    assert mul([[0,-1],[1,0]], [[0,-1],[1,0]]) == [[-1,0],[0,-1]]
    print("Transverse Laplacian cancels on both harmonic factors")


def algebra_dimension(x, y):
    # The Lie words below have small Gaussian integer entries, exact in
    # binary floating point. Nonzero minors modulo 101 certify real rank.
    basis = []
    todo = [x, y]
    for m in todo:
        assert adj(m) == lin((-1, m)) and trace(m) == 0 and block(m) == m
        entries = [v for row in m for z in row for v in (z.real, z.imag)]
        assert all(int(v) == v and abs(v) < 10**6 for v in entries)
        if rank(basis+[list(map(int, entries))]) > len(basis):
            basis.append(list(map(int, entries)))
            todo.extend([bracket(m, x), bracket(m, y)])
    return len(basis)


def fine_algebra():
    c = bracket(A, B)
    assert norm2(c) == 10
    w = bracket(A, c)
    assert w == lin((-4, imag(3, 4)), (-1, J(3, 5)))
    assert algebra_dimension(A, B) == 8
    print("Fine commutator norm squared 10, Lie rank 8 modulo 101")


def interferometer():
    assert mul(A, A, A) == lin((-1, A))
    assert mul(B, B, B) == lin((-2, B))
    u = lin((1, ID), (-1, A), (1, mul(A, A)))
    v = lin((1, ID), (1, mul(B, B)))
    assert mul(adj(u), u) == mul(adj(v), v) == ID
    a, b = mul(u, v), mul(v, u)
    assert all(a[i][j]*b[i][j] == 0 for i in range(2, 5) for j in range(2, 5))
    # Subtract two idle coarse levels from the trace.
    assert trace(mul(adj(a), b))-2 == 0
    assert trace(mul(adj(a), a))-2 == 3
    print("Two pulse orders: pair overlap 0, same-order overlap 1")


def paired_field():
    # Work with 84 M and 5 exp(xT), so C and C' are scaled by 2100.
    m = lin((280, e(1,4)), (-140j, e(1,5)), (-280, e(2,3)),
            (-105j, e(5,3)), (300j, e(1,3)))
    assert mul(m,m,m) == ZERO
    assert all(row[0] == row[1] == 0 for row in m)
    r = lin((5, ID), (4, T), (2, mul(T,T)))
    assert mul(adj(r), r) == lin((25, ID))
    c = mul(adj(r), m, r)
    cp = bracket(c, T)
    x = lin((1, J(2,1)), (1, A), (1j, e(1,1)), (-1j, e(3,3)))
    y = lin((1, imag(2,1)), (1, B))
    assert block(cp) == lin((2100, x))
    assert block(lin((1j, cp))) == lin((2100, y))
    assert trace(mul(adj(T), m)) == 300j
    assert trace(mul(adj(T), c)) == 7500j
    du = lin((1, c), (-3750j, T), (-1, block(c)))
    assert trace(mul(adj(T), du)) == 0
    assert algebra_dimension(x, y) == 12
    print("Paired field: both projected derivatives exact, Lie rank 12 modulo 101")
    print("Shift cancels both mixed setting stresses")
    # Sample away from the real axis too. Recover the three independent
    # stress functions at a new point from frequencies -4,...,4 alone.
    def stresses(angle):
        z = angle+.29j
        def rot(z):
            return lin((1, ID), (cmath.sin(z), T), (1-cmath.cos(z), mul(T,T)))
        h = mul(rot(-z), lin((1/84, m)), rot(z))
        arc = lin((1, h), (-25j/14, T), (-1, block(h)))
        assert abs(trace(mul(adj(T), arc))) < 1e-12
        prime = bracket(h, T)
        return (norm2(arc), norm2(block(prime)), norm2(block(lin((1j, prime)))))
    angles = [2*pi*j/16 for j in range(16)]
    data = list(zip(*(stresses(t) for t in angles)))
    for f, expected in zip(data, stresses(.391)):
        fit = sum(value*cmath.exp(1j*k*(.391-t))/16 for k in range(-4,5)
                  for t, value in zip(angles, f))
        assert abs(fit-expected) < 1e-10
    print("Paired sources reproduced from modes -4 through 4 to 1e-10")


if __name__ == "__main__":
    frame()
    fine_algebra()
    interferometer()
    paired_field()
    print("PASS")
