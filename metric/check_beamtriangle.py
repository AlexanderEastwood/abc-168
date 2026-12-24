"""Exact local and boundary algebra for beamtriangle.md. No PDE solver."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from random import Random


def add(*polys):
    out = {}
    for p in polys:
        for k, x in p.items():
            out[k] = out.get(k, 0) + x
    return {k: x for k, x in out.items() if x}


def mul(*polys):
    out = {(0, 0): F(1)}
    for p in polys:
        if not isinstance(p, dict):
            p = {(0, 0): p}
        nxt = {}
        for (a, b), x in out.items():
            for (c, d), y in p.items():
                k = (a+c, b+d)
                nxt[k] = nxt.get(k, 0) + x*y
        out = nxt
    return add(out)


X, Y = {(1, 0): F(1)}, {(0, 1): F(1)}
e1, e2 = (1, 0), (0, 1)


def diff(p, *directions):
    for u, v in directions:
        p = add({(i-1, j): u*i*x for (i, j), x in p.items() if i},
                {(i, j-1): v*j*x for (i, j), x in p.items() if j})
    return p


def lap(p):
    return add(diff(p, e1, e1), diff(p, e2, e2))


def value(p, *directions):
    return diff(p, *directions).get((0, 0), F(0))


def data(p, tangent, normal, h):
    # Derivatives along the edge of f, f_n and f_nn at the vertex.
    line = {(2, 0): h/2}
    def restrict(q):
        return {(k, 0): value(q, *([tangent]*k))/factorial(k) for k in range(5)}
    vt = restrict(diff(p, tangent))
    fn = mul(F(1, 2), restrict(diff(p, normal)))
    fnn = mul(F(-1, 2), add(diff(line, e1, e1), mul(fn, fn), mul(vt, diff(line, e1))))
    def deriv(i, j):
        return value([line, fn, fnn][j], *([e1]*i))
    return deriv


def corner(c, s, r):
    assert c*c+s*s == 1 and s > 0
    a, b = e1, (c, s)
    n, m = e2, (s, -c)
    h, g, k = 4*c*r, 3*s*r, -2*c*r
    # Planar Hessian F = [[h,g],[g,k]], normal-normal tide k.
    assert h+2*k == 0
    assert h*c*c+2*g*c*s+k*s*s == h
    assert h*s*s-2*g*s*c+k*c*c == k
    assert g*(s*s-c*c)+(h-k)*c*s == g
    vx = add(mul(h, X), mul(g, Y))
    vy = add(mul(g, X), mul(k, Y))
    norm = add(mul(vx, vx), mul(vy, vy))
    rad = add(mul(X, X), mul(Y, Y))
    v = add(mul(X, vx), mul(Y, vy), mul(-(h+k)/2, rad),
            mul(F(-1, 12), rad, norm), mul((h*h+2*g*g+k*k)/96, rad, rad))
    assert not add(lap(v), norm)
    A, B = data(v, a, n, h), data(v, b, m, h)
    def mixed(w, i, j):
        if j == 0:
            return w(i, 0)
        if j == 1:
            return c*w(i+1, 0)+s*w(i, 1)
        return c*c*w(i+2, 0)+2*c*s*w(i+1, 1)+s*s*w(i, 2)
    for i, j in product(range(3), repeat=2):
        assert mixed(A, i, j) == mixed(B, j, i)
    assert (A(2, 0), A(1, 1), A(0, 2)) == (h, g, k)


def controls(points):
    # Jacobian of the three affine integrals and two shift integrals.
    # Column coordinate pairs encode P at the vertices and the last three
    # coordinates encode Im P'. Row scalings remove edge lengths and halves.
    rows = []
    for i in range(3):
        j = (i+1) % 3
        row = [F(0)]*9
        for k in range(2):
            row[2*i+k] = F(points[i][k]-points[j][k])
            row[2*j+k] = -row[2*i+k]
        rows.append(row)
    for i in range(2):
        row = [F(0)]*9
        row[6+i], row[7+i] = F(-1), F(1)
        rows.append(row)
    pivots = {}
    for row in rows:
        for j, x in enumerate(row):
            if x:
                if j not in pivots:
                    pivots[j] = [y/x for y in row]
                    break
                for k in range(9):
                    row[k] -= x*pivots[j][k]
    assert len(pivots) == 5


def tests():
    rng = Random(19)
    count = 0
    for t in [F(i, 7) for i in range(1, 21)]:
        c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        for r in [F(-1), F(0), F(4, 9)]:
            corner(c, s, r)
            count += 1
    print(f"Planar constraint and nine overlapping jets: {count} corners")
    for _ in range(250):
        ft, vt, vn, ftt, vtt = [F(rng.randint(-14, 14), 5) for _ in range(5)]
        fn = vn/2
        fnn = -(ftt+fn**2+vt*ft)/2
        vnn = -ft**2-fn**2-vtt
        assert vn-2*fn == 0
        assert -(vtt+vnn-2*ftt-2*fnn)-ftt+(vt-2*ft)*ft+ft**2 == 0
        controls([(0, 0), (rng.randrange(1, 21), 0),
                  (rng.randint(-15, 30), rng.randrange(1, 21))])
    print("Screen cancellation and rank-five length/shift controls: 250 cases")
    # A polynomial test of the Gaussian correction at an edge. Only the
    # constant term of exp(-M n^2) contributes to its second derivative.
    for i in range(1, 15):
        line1 = add(X, mul(i, Y))
        line2 = add(X, {(0, 0): -1}, mul(i-1, Y))
        q = mul(Y, Y, line1, line1, line1, line2, line2, line2,
                add(X, Y, {(0, 0): i}), F(1, 8))
        edge = {(j, k): x for (j, k), x in diff(q, e2, e2).items() if not k}
        t = add(X, {(0, 0): -1})
        assert edge == mul(F(1, 4), X, X, X, t, t, t, add(X, {(0, 0): i}))
    print("Second-normal boundary correction: 14 exact polynomials")


if __name__ == "__main__":
    tests()
