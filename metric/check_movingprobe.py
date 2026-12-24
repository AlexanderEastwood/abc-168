"""Exact checks for massive spin records, with unnormalized 2 by 2 matrices."""
from fractions import Fraction as Q
from itertools import product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(u, v):
    x, y, z = u
    X, Y, Z = v
    return y*Z-z*Y, z*X-x*Z, x*Y-y*X


def add(u, v):
    return tuple(a+b for a, b in zip(u, v))


def scale(c, v):
    return tuple(c*a for a in v)


def mat(t, x, y, z):
    return (t+z, x-1j*y, x+1j*y, t-z)


def mul(u, v):
    a, b, c, d = u
    e, f, g, h = v
    return (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)


def adj(m):
    a, b, c, d = m
    return tuple(z.conjugate() for z in (a, c, b, d))


def det(m):
    a, b, c, d = m
    return a*d-b*c


def inv_num(m):
    a, b, c, d = m
    return d, -b, -c, a


def exact_small(m):
    # All matrix arithmetic uses Gaussian integers within exact binary64 range.
    return all(abs(z) < 2**42 and int(z.real) == z.real and int(z.imag) == z.imag
               for z in m)


def rotation(b, t, den):
    top, bottom = cross(b, t), den**2 + dot(b, t)
    assert bottom > 0
    return tuple(Q(x, bottom) for x in top)


def polar_and_readout():
    # b and t below stand for the integer numerators of b/5 and t/5.
    den = 5
    settings = [(2, 0, 0), (0, 2, 0), (0, 0, 0), (-1, 4, 1), (1, 2, -3)]
    count = 0
    for b in product(range(-4, 5), repeat=3):
        if dot(b, b) >= den**2:
            continue
        L = mat(den, *b)
        for t in settings:
            C = mat(den, *t)
            P = mul(C, C)
            D = mul(L, C)
            P_out = mul(D, adj(D))
            left = mul(adj(L), mul(inv_num(P_out), L))
            assert left == scale(det(L)**2, inv_num(P))
            w, v = den**2+dot(b, t), cross(b, t)
            R = mat(w, *scale(1j, v))
            assert mul(R, adj(R)) == scale(w*w+dot(v, v), (1, 0, 0, 1))
            H = mul(D, adj(R))
            assert adj(H) == H and H[0].real > 0 and det(H).real > 0
            assert mul(H, H) == scale(det(R), P_out)
            assert all(exact_small(m) for m in (L, C, P, P_out, left, H, mul(H, H)))
            # Imaginary quaternion length, squared and bounded by |b|^2 |t|^2.
            assert Q(dot(v, v), w*w+dot(v, v)) <= Q(dot(b, b)*dot(t, t), den**4)
            count += 1

        directions = []
        for t in settings[:2]:
            a = scale(Q(den, dot(t, t)), t)
            d = rotation(b, t, den)
            direction = add(a, cross(a, d))
            correct = add(a, scale(Q(1, den), b))
            assert not any(cross(correct, direction)) and dot(correct, direction) > 0
            directions.append(direction)
        assert any(cross(*directions))
    print(count, "boost and momentum pairs, inner products, polar rotations, speed bound")
    print(count//len(settings), "unambiguous two-ray intersections after rest calibration")

    # |t|=4/5 with perpendicular axes. The ambiguous chord has b_x+b_y=-5/4.
    tests = [(4, 0, 0), (0, 4, 0)]
    boosts = [(-i, i-25, 0) for i in range(7, 19)]
    boosts = [b for b in boosts if dot(b, b) < 400]
    observations = {tuple(rotation(b, scale(4, t), 20) for t in tests) for b in boosts}
    assert len(observations) == 1 and len(boosts) > 1
    print(len(boosts), "different boosts on an ambiguous chord, identical spin rotations")


def trine():
    for i in range(1, 100):
        z2 = min(Q(i, 100), Q(2, 3))
        # c=-z in the angular formula gives squared imaginary radius z^2.
        assert z2*(1-z2)/(1-2*z2+z2) == z2
        h = 1-z2-z2/2
        gram = [[Q(1, 3) if j == k else h/3
                 for j in range(3)] for k in range(3)]
        assert 1-z2 >= z2/2
        for eigenvalue, v in ((1-z2, (1, 1, 1)), (z2/2, (1, -1, 0)),
                              (z2/2, (1, 1, -2))):
            assert tuple(dot(row, v) for row in gram) == scale(eigenvalue, v)
        # Two messages separate a singleton from a pair.
        assert 1-(1+(1+abs(h)))/3 == z2/2
    assert h == 0 and 1-Q(1, 3)**2 == Q(8, 9)
    print("99 speed limits: equal-azimuth triple spectra and one-bit recovery")


def bell():
    basis = [mat(1, 0, 0, 0), mat(0, 1j, 0, 0),
             mat(0, 0, 1j, 0), mat(0, 0, 0, 1j)]
    # Acting on one side of a Bell pair gives the matrix in row order.
    for i, v in enumerate(basis):
        for j, w in enumerate(basis):
            assert sum(a.conjugate()*b for a, b in zip(v, w)) == 2*(i==j)
    for i in range(1, 11):
        # Amplitude damping followed by each of the four Pauli rotations.
        den = 121+i*i
        A, B = (den, 0, 0, 121-i*i), (0, 22*i, 0, 0)
        assert add(mul(adj(A), A), mul(adj(B), B)) == scale(den*den, basis[0])
        for U in basis:
            numer = 0
            for V, K in product(basis, (A, B)):
                H = mul(U, mul(K, V))
                z = H[0]+H[3]
                numer += z.real**2 + z.imag**2
            assert numer == 4*den*den
    print("40 recovering channels: Bell test probability sums equal one")


if __name__ == "__main__":
    polar_and_readout()
    trine()
    bell()
    from fractions import Fraction as Q
    for n in range(2,101):
        # A full set of powers of an (n+1)st root of unity sums to zero.
        weights = [(n-2*j) % (2*n+2) for j in range(n+1)]
        assert sorted(weights)==list(range(n%2,2*n+2,2))
    assert 1-(1-Q(1,3))**2 == Q(5,9) < Q(2,3) < 1-(1-Q(2,3))**2 == Q(8,9)
    print("99 symmetric trace cancellations and both two-slot reversals")
