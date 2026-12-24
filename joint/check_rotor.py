"""Check the invariant rotor dynamics and sharp alignment bound, Python 3.9+."""
from cmath import exp
from math import acos, cos, pi, sin, sqrt


def eye(d):
    return [[int(j == i) for j in range(d)] for i in range(d)]


def mul(a, b):
    return [[sum(u*v for u, v in zip(row, col)) for col in zip(*b)] for row in a]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def norm2(a):
    return sum(abs(z)**2 for row in a for z in row)


def lin(x, a, y, b):
    return [[x*u + y*v for u, v in zip(r, s)] for r, s in zip(a, b)]


def bracket(a, b):
    return lin(1, mul(a, b), -1, mul(b, a))


def unit(d, i, j):
    x = [[0]*d for _ in range(d)]
    x[i][j] = 1
    return x


def spectrum(d):
    # Keep the off-diagonal basis unnormalized, weighting by twice
    # the inverse squared norm. All complex entries are Gaussian integers.
    basis = []
    for i in range(d):
        basis.append((2, unit(d, i, i)))
        for j in range(i):
            a, b = unit(d, i, j), unit(d, j, i)
            basis += [(1, lin(1, a, 1, b)), (1, lin(1j, a, -1j, b))]
    for i in range(d):
        for j in range(d):
            x = unit(d, i, j)
            y = [[0]*d for _ in range(d)]
            for weight, t in basis:
                y = lin(1, y, weight, bracket(t, bracket(t, x)))
            assert y == lin(4*d, x, -4*tr(x), eye(d))


def phases():
    # Eisenstein arithmetic: (a,b) = a + b omega, omega^2 = -1-omega.
    def times(x, y):
        a, b = x
        c, d = y
        return a*c-b*d, a*d+b*c-b*d

    def add(x, y):
        return x[0]+y[0], x[1]+y[1]

    # First kick entries a,b,b. After the kinetic wait multiply the
    # resulting entries by 3 sqrt(3) to keep integral coefficients.
    def aligned(a, b, z):
        total = add(a, add(b, b))
        def numerator(t):
            return add(total, times(z, add(times((3, 0), t), times((-1, 0), total))))
        def modulus(t):
            u, v = t
            return u*u-u*v+v*v
        hit, miss = modulus(numerator(a)), modulus(numerator(b))
        assert hit+2*miss == 27
        return hit

    assert aligned((1, 0), (-1, 0), (-1, 0)) == 25
    assert aligned((0, 1), (1, 0), (-1, -1)) == 27
    print("Exact alignment probabilities: passive 1/3, sign 25/27, phase 1")


def evolve(x, v, duration, samples, steps=200):
    # Include all d^2 amplitudes and the common phase. Fourth-order
    # Runge-Kutta integrates i X' = X - tr(X) I / d + V X.
    ident = eye(len(x))
    h = duration/steps
    def rhs(y):
        return lin(-1j, lin(1, y, 1, mul(v, y)), 1j*tr(y)/len(y), ident)
    for k in range(steps+1):
        if k in samples:
            assert abs(norm2(x)-1) < 1e-8
            yield k*h, x
        if k == steps:
            break
        a = rhs(x)
        b = rhs(lin(1, x, h/2, a))
        c = rhs(lin(1, x, h/2, b))
        e = rhs(lin(1, x, h, c))
        x = lin(1, x, h/6, lin(1, lin(1, a, 1, e), 2, lin(1, b, 1, c)))


def test_trajectory(d, r):
    # Use a non-diagonal target. The first r Fourier columns span its range.
    e = [[sum(exp(2j*pi*(i-j)*k/d) for k in range(r))/d
          for j in range(d)] for i in range(d)]
    b = lin(1, eye(d), -1, e)
    assert norm2(lin(1, mul(e, e), -1, e)) < 1e-25
    alpha, speed = acos(sqrt(r/d)), sqrt(r*(d-r))/d
    end = alpha/speed
    init = lin(1/sqrt(d), e, -1j/sqrt(d), b)
    v = lin(r/d, e, (d-r)/d, b)
    points = {0, 50, 100, 150, 200}
    for t, x in evolve(init, v, end, points):
        angle = alpha-speed*t
        formula = lin(cos(angle)/sqrt(r), e, -1j*sin(angle)/sqrt(d-r), b)
        assert norm2(lin(exp(1j*t), x, -1, formula)) < 1e-16
        assert abs(norm2(mul(e, x))-cos(angle)**2) < 1e-8
    if (d, r) == (3, 1):
        finite = pi*sqrt(3)/2
        for t, x in evolve(lin(1/sqrt(d), eye(d), 0, e), b, finite, points):
            prob = 1-2*cos(t/sqrt(3))**2/3
            assert abs(norm2(mul(e, x))-prob) < 1e-8
        print(f"Triplet hit times in gap units: optimal {end:.6f}, "
              f"phase {2*pi/3:.6f}, constant {finite:.6f}")


if __name__ == "__main__":
    for d in (2, 3, 4):
        spectrum(d)
    print("Kinetic double commutator checked on all matrix units for d=2,3,4")
    phases()
    tests = [(d, r) for d in range(2, 6) for r in range(1, d)]
    for d, r in tests:
        test_trajectory(d, r)
    print("Full matrix propagation agrees to 1e-8 for all ranks in d=2,3,4,5")
    print("PASS")
