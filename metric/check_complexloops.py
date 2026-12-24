"""Finite checks for complexloops.md. Python 3.9+, standard library only."""
from fractions import Fraction
from itertools import combinations, product
from math import sqrt

BITS = tuple(product((0, 1), repeat=4))
I = ((1, 0), (0, 1))


def transpose(a):
    return tuple(zip(*a))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mul(a, b):
    return tuple(tuple(dot(row, col) for col in transpose(b)) for row in a)


def det(a):
    (x, y), (z, t) = a
    return x*t-y*z


def inv(a):
    assert det(a) == 1
    (x, y), (z, t) = a
    return ((t, -y), (-z, x))


def mat(x, y):
    # Product of an upper shear and a lower shear.
    return ((1+x*y, x), (y, 1))


def conjugate(a):
    return tuple(tuple(x.conjugate() for x in row) for row in a)


def eps(a, b):
    return b-a


# These integer-component vectors represent 2u and 2v.
U = tuple(eps(i, k)*eps(j, l) for i, j, k, l in BITS)
V = tuple(eps(i, j)*eps(k, l) for i, j, k, l in BITS)


def transport(p, q):
    # Apply the actual four-slot tensor product to 2u.
    a = (p, p, q, q)
    out = []
    for target in BITS:
        amp = 0
        for src, sign in zip(BITS, U):
            term = sign
            for k in range(4):
                term *= a[k][target[k]][src[k]]
            amp += term
        out.append(amp)
    return out


def square(p, q):
    # Small Gaussian integers and dyadic rationals throughout these identities.
    out = transport(p, q)
    m = mul(inv(p), q)
    w = (m[0][0]+m[1][1])/2
    assert det(m) == 1
    assert dot(V, out) == 2
    assert dot(U, out) == 4*w*w
    assert det(((m[0][0]-1, m[0][1]), (m[1][0], m[1][1]-1))) == 2-2*w
    return w*w


def norm(a):
    t = sum(abs(v)**2 for row in a for v in row)
    # Largest singular value for det=1.
    return sqrt((t+sqrt(max(0, t*t-4)))/2)


def readout(p, q, z):
    # Numerically measure the accepted pairings. Different carrier phases.
    gain = 1j/(norm(p)*norm(q))**2
    out = transport(p, q)
    a = gain*dot(V, out)/4
    b = gain*(2*dot(U, out)-dot(V, out))/(4*sqrt(3))
    accept = abs(a)**2+abs(b)**2
    assert abs(gain)**2/4-1e-14 <= accept <= 1+1e-13
    assert abs(accept-abs(gain)**2*(1+abs(4*z-1)**2/3)/4) < 1e-13
    # Born probabilities of the plus eigenvectors on each axis.
    probs = (abs(a+b)**2/(2*accept), abs(a-1j*b)**2/(2*accept),
             abs(a)**2/accept)
    assert all(-1e-14 <= v <= 1+1e-14 for v in probs)
    x, y, axis_z = (2*v-1 for v in probs)
    reconstructed = (1+sqrt(3)*(x+1j*y)/(1+axis_z))/4
    assert abs(reconstructed-z) < 1e-10*(1+abs(z))
    return accept


def check_filters():
    assert dot(U, U) == dot(V, V) == 4 and dot(U, V) == 2
    left, right = mat(1j, -1), mat(1, -1j)
    gates = (I, mat(1, 1j), mat(1j, 1j), mat(-1, 1), mat(1+1j, 1),
             ((0, -1), (1, 0)), ((2, 0), (0, 0.5)))
    nonreal = 0
    for p, q in product(gates, repeat=2):
        z = square(p, q)
        act = lambda k: mul(mul(left, k), inv(right))
        assert square(act(p), act(q)) == z
        assert square(conjugate(p), conjugate(q)) == z.conjugate()
        assert square(p, tuple(tuple(-x for x in row) for row in q)) == z
        assert abs(readout(p, q, z)-readout(conjugate(p), conjugate(q),
                                            z.conjugate())) < 1e-13
        nonreal += int(z.imag != 0)
    assert nonreal > 0
    assert abs(readout(I, I, 1)-1) < 1e-13
    assert abs(norm(gates[-1])**(-4)-1/16) < 1e-14
    print("Four-slot identities, bilateral frame changes, lift signs, Pauli readout:",
          len(gates)**2, "path pairs,", nonreal, "nonreal trace squares")
    print("Optimal worst-input probability, diag(2,1/2): 1/16")


PAIRS = ((0, 1), (0, 2), (0, 3), (2, 3), (3, 1), (1, 2))


def wedge(x, y):
    return tuple(x[i]*y[j]-x[j]*y[i] for i, j in PAIRS)


def J(x, y):
    return dot(x, y[3:]+y[:3])


def coeff(b):
    # Independent symmetric coordinates, diagonal and strict upper triangle.
    return tuple(x*x for x in b)+tuple(2*x*y for x, y in combinations(b, 2))


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def rank(rows):
    pivots = {}
    for row in rows:
        v = list(map(Fraction, row))
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in pivots:
                pivots[i] = [x/v[i] for x in v]
                break
            v = [x-v[i]*y for x, y in zip(v, pivots[i])]
    return len(pivots)


def check_planes():
    vecs = [(2,)+r for r in product((-1, 0, 1), repeat=3) if dot(r, r) <= 2]
    assert all(x[0] > 0 and x[0]**2 > dot(x[1:], x[1:]) for x in vecs)
    planes = [wedge(x, y) for x, y in combinations(vecs, 2)]
    assert all(J(b, b) == 0 for b in planes)
    rows = [coeff(b) for b in planes]
    b = wedge((2, 0, 0, 0), (2, 1, 0, 0))
    c = wedge((2, 0, 1, 0), (2, 0, 0, 1))
    joint = add(b, c)
    assert J(b, c) == 2 and J(joint, joint) == 4
    assert rank(rows) == 20 and rank(rows+[coeff(joint)]) == 21
    print("Rational measurement ranks with future timelike steps: 20 planar, 21 with joint")
    f = tuple(tuple(int(i == j)+1j*int(i+3 == j) for j in range(6))
              for i in range(3))
    plus, minus = f, conjugate(f)
    for sign, rows in ((1, plus), (-1, minus)):
        for i, x in enumerate(rows):
            for j, y in enumerate(rows):
                assert J(x, y) == sign*2j*int(i == j)
                assert J(x, tuple(t.conjugate() for t in y)) == 0

    def gram(rows, probe):
        a = tuple(dot(row, probe) for row in rows)
        return dot(a, a)

    assert all(gram(plus, p) == gram(minus, p) for p in planes)
    assert gram(plus, joint)-gram(minus, joint) == 8j
    print("Opposite chiralities: planar differences zero, joint difference 8i")


def check_leading():
    # M(t) = upper(t*x) lower(t*y), det=1. t=h^2.
    # The leading generator is T(a), a=(i*(x+y), y-x, 0).
    x, y = 1+1j, 2-1j
    a = (1j*(x+y), y-x, 0)
    g = dot(a, a)
    assert g == -4*x*y and g.imag != 0
    for k in range(1, 6):
        t = 2.0**(-k)
        z = square(I, mat(t*x, t*y))
        assert 4*(1-z)/(t*t) == g-t*t*(x*y)**2
    print("Exact small-loop shear family: 4(1-z)/h^4 = G - h^4*(xy)^2")


def check_signed_loss():
    # Divide out the common square root of 2i. Work in rational pairs.
    for k in range(3, 33):
        t = Fraction(1, k)
        for a, b in ((t, 0), (0, t)):
            roots = ((1+a, b), (1-a, -b), (1, 0))
            w2 = a*a - b*b
            scale2 = 3 / (3 + 2*w2)
            assert sum(2*x*y for x, y in roots) == 0
            assert sum(y for _, y in roots) == 0
            trace = scale2 * sum(x*x-y*y for x, y in roots)
            assert trace == 3
            loss = 3*trace - scale2*sum(x for x, _ in roots)**2
            assert loss == 18*w2/(3+2*w2) and loss*w2 > 0
    print("Fixed trace 6i, same chirality: opposite signs for 30 pairs")


if __name__ == "__main__":
    check_filters()
    check_planes()
    check_leading()
    check_signed_loss()
