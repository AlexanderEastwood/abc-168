"""Exact finite symbol and weak contrast checks for nullscore.md. Python 3.9+."""
from fractions import Fraction as Q
from math import prod

AXES = range(3)
PAIRS = [((i+1) % 3, (i+2) % 3) for i in AXES]


def rank(rows):
    a = [list(map(Q, row)) for row in rows]
    h = 0
    for j in range(len(a[0])):
        i = next((i for i in range(h, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[h], a[i] = a[i], a[h]
        for i in range(h+1, len(a)):
            if a[i][j]:
                mult = a[i][j] / a[h][j]
                a[i] = [x - mult*y for x, y in zip(a[i], a[h])]
        h += 1
    return h


def complex_rank(real, imag):
    # Restrict scalars from Q(i) to Q.
    rows = [x + [-t for t in y] for x, y in zip(real, imag)]
    rows += [y + x for x, y in zip(real, imag)]
    n = rank(rows)
    assert n % 2 == 0
    return n//2


def symbol_map(roots, k):
    # Omit a common 1/(2i). Columns are the twelve connection components.
    real, imag = [], []
    for i, l in [(i, i) for i in AXES] + PAIRS:
        u, v = [0]*12, [0]*12
        for row, col in ((i, l), (l, i)):
            j, m = PAIRS[row]
            t = 4*col
            u[t+1+m] += roots[row]*k[1+j]
            u[t+1+j] -= roots[row]*k[1+m]
            v[t+1+row] += roots[row]*k[0]
            v[t] -= roots[row]*k[1+row]
        real.append(u)
        imag.append(v)
    return real, imag


def hessian(roots, kind):
    # Diagonal and three symmetric off-diagonal coordinates.
    r = list(map(Q, roots))
    x = [t*t for t in r]
    H = [[Q(0)] * 6 for _ in range(6)]
    for i in AXES:
        for j in AXES:
            if kind == 'det':
                # Divide by the common positive determinant cube root.
                H[i][j] = (int(i == j) - Q(1, 3))/(x[i]*x[j])
            else:
                H[i][j] = (int(i == j)*sum(r)/r[i]-1)/(3*r[i]*r[j])
    for z, (i, j) in enumerate(PAIRS, 3):
        H[z][z] = (2/(x[i]*x[j]) if kind == 'det' else
                   4*sum(r)/(3*r[i]*r[j]*(r[i]+r[j])))
    if kind == 'split':
        # Add the discriminant divided by trace^5, differentiating its log.
        S = sum(x)
        g = prod((x[i]-x[j])**2 for i, j in PAIRS)/S**5
        L = [sum(2/(x[i]-x[j]) for j in AXES if j != i)-5/S for i in AXES]
        for i in AXES:
            for j in AXES:
                term = (2/(x[i]-x[j])**2 if i != j else
                        -sum(2/(x[i]-x[l])**2 for l in AXES if i != l))
                H[i][j] += g*(L[i]*L[j]+term+5/S**2)
        for z, (i, j) in enumerate(PAIRS, 3):
            H[z][z] += 2*g*(L[i]-L[j])/(x[i]-x[j])
    assert rank(H) == 5
    assert all(sum(row[i]*x[i] for i in AXES) == 0 for row in H)
    return H


def mulmat(a, b):
    cols = list(zip(*b))
    return [[sum(u*v for u, v in zip(r, c) if u and v) for c in cols] for r in a]


def combine(a, b, sign):
    return [[u+sign*v for u, v in zip(x, y)] for x, y in zip(a, b)]


def modes(roots, kind):
    H = hessian(roots, kind)
    answer = []
    for axis in (0, 1, 2, 3):
        k = [1, 0, 0, 0]
        k[axis] = 1
        u, v = symbol_map(roots, k)
        assert complex_rank(u, v) == (5 if axis else 6)
        a = mulmat(list(zip(*u)), H)
        b = mulmat(list(zip(*v)), H)
        # Transpose, not conjugate transpose, in the bilinear symbol.
        re = combine(mulmat(a, u), mulmat(b, v), -1)
        im = combine(mulmat(a, v), mulmat(b, u), 1)
        answer.append(12 - complex_rank(re, im) - 7)
    return answer


def contrast(c):
    # Cubic jets in s for U=t*r+2s.
    def mul(a, b):
        return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(4)]

    def inverse(a):
        assert a[0] == 1
        return [1, -a[1], a[1]**2-a[2], -a[1]**3+2*a[1]*a[2]-a[3]]

    A = [1, -2, c, 0]
    r = mul([0, -2, 1, 0], inverse(A))
    t = mul(mul(A, A), inverse([1, -1, 1-c, 0]))
    U = mul(t, r)
    U[1] += 2
    t[0] -= 1
    d2 = mul(t, t)
    d3 = mul(d2, t)
    assert U == [v*Q(1, 3)-w*(2*c+3)*Q(1, 27) for v, w in zip(d2, d3)]
    a, b, e, f = c, 2*c-1, 4*c-3, 8*c-6
    delta = (b*e-a*f)**2 - 4*(b*b-a*e)*(e*e-b*f)
    coefficient = Q(1, 3)-2*(2*c+3)*Q(1, 27)
    assert delta == 4*c-3 == -27*coefficient
    return coefficient


if __name__ == "__main__":
    for roots in ((4, 5, 6), (19, 20, 21), (99, 100, 101)):
        values = [modes(roots, kind) for kind in ('root', 'det', 'split')]
        assert values[0] == values[1] == [0, 2, 2, 2]
        assert values[2] == [0, 1, 1, 1]
        print("Root ratios", roots, "modes (time, three null axes):", values)
    cs = [Q(i, 4) for i in range(-12, 13)]
    assert [c for c in cs if contrast(c) == 0] == [Q(3, 4)]
    assert contrast(Q(1)) == Q(-1, 27)
    print("25 cubic jets. Contrast coefficient: square root 0, determinant -1/27")
