"""Exact finite checks for polarwaves.md. Python standard library only.

P stores rational polynomials in t,s, discarding total degree above N.
Taking a derivative costs one reliable degree. All comparisons account for it.
"""
from fractions import Fraction as F
from math import factorial


N = 11


class P:
    def __init__(self, q=0):
        if isinstance(q, P):
            self.c = q.c
        elif isinstance(q, dict):
            self.c = {k: F(v) for k, v in q.items() if v and sum(k) <= N}
        else:
            self.c = {(0, 0): F(q)} if q else {}

    def __add__(self, y):
        a = self.c.copy()
        for k, v in P(y).c.items():
            a[k] = a.get(k, 0) + v
        return P(a)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.c.items()})

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return y + (-self)

    def __mul__(self, y):
        b = P(y).c
        a = {}
        for (i, j), v in self.c.items():
            for (k, l), w in b.items():
                if i+j+k+l <= N:
                    key = i+k, j+l
                    a[key] = a.get(key, 0) + v*w
        return P(a)

    __rmul__ = __mul__

    def d(self, nt=0, ns=0):
        out = self
        for _ in range(nt):
            out = P({(i-1, j): i*v for (i, j), v in out.c.items() if i})
        for _ in range(ns):
            out = P({(i, j-1): j*v for (i, j), v in out.c.items() if j})
        return out

    def diagonal(self):
        a = {}
        for (i, j), v in self.c.items():
            a[i+j, 0] = a.get((i+j, 0), 0) + v
        return P(a)

    def swapped(self):
        return P({(j, i): v for (i, j), v in self.c.items()})

    def check(self, other, cutoff=N):
        diff = {k: v for k, v in (self-other).c.items() if sum(k) <= cutoff}
        assert not diff, diff


def volterra(kernel, gram):
    # integral_s^t kernel(r,s) gram(t,r) dr
    a = {}
    for (i, j), q in kernel.c.items():
        for (k, l), u in gram.c.items():
            m = i+l+1
            if m+j+k <= N:
                a[k+m, j] = a.get((k+m, j), 0) + q*u/m
                a[k, j+m] = a.get((k, j+m), 0) - q*u/m
    return P(a)


def mat(a, b, c, d):
    return (P(a), P(b), P(c), P(d))


I = mat(1, 0, 0, 1)
ZERO = mat(0, 0, 0, 0)


def tr(a):
    return a[0], a[2], a[1], a[3]


def det(a):
    return a[0]*a[3] - a[1]*a[2]


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def mul(a, b):
    return (a[0]*b[0] + a[1]*b[2], a[0]*b[1] + a[1]*b[3],
            a[2]*b[0] + a[3]*b[2], a[2]*b[1] + a[3]*b[3])


def fundamental(h, vertex):
    # Solve univariate J'' = H(t)J with power-series coefficients.
    js = [ZERO, I] if vertex else [I, ZERO]
    coeffs = [tuple(P(x.c.get((i, 0), 0)) for x in h) for i in range(N)]
    for m in range(N-1):
        val = ZERO
        for i in range(m+1):
            val = add(val, mul(coeffs[i], js[m-i]))
        js.append(tuple(F(1, (m+2)*(m+1))*x for x in val))
    return tuple(P({(i, 0): x.c.get((0, 0), 0)
                    for i, x in enumerate(row)}) for row in zip(*js))


def determinant(c, b, vertex):
    # Propagator from s to t using the inverse symplectic transfer at s.
    if vertex:
        r = tuple(-x.swapped() for x in tr(b))
        q = tuple(x.swapped() for x in tr(c))
    else:
        r = tuple(x.d(1).swapped() for x in tr(b))
        q = tuple(-x.d(1).swapped() for x in tr(c))
    return det(add(mul(c, r), mul(b, q)))


def reconstruct(c, b, k, gram, vertex):
    d = determinant(c, b, vertex)
    if vertex:
        m, weight = 3, F(1, 2)
        khat = F(1, 8)*d.d(4).diagonal()
    else:
        m, weight = 1, F(1)
        khat = F(1, 2)*d.d(2).diagonal()
    # The parallel determinant uses a differentiated fundamental matrix at s.
    cutoff = N - (not vertex) - 3 - m
    khat.check(k, cutoff)
    f = F(1, 4)*(2*khat.d(1)*d + 4*khat*d.d(1) - d.d(3))
    f.check(volterra(d, gram), cutoff+m)
    rhs, kernel = -weight*f.d(ns=m), weight*d.d(ns=m)
    g = P()
    for _ in range(cutoff+1):
        g = rhs + volterra(kernel, g)
    g.check(gram, cutoff)
    return cutoff


def axes(c, b):
    # Three measured increments give det(C) times C^-1 B.
    d = det(c)

    def inc(x, y):
        return det(add(c, mul(b, mat(x*x, x*y, x*y, y*y))))-d

    u, v = inc(1, 0), inc(0, 1)
    w = F(1, 2)*(inc(1, 1)-u-v)
    z = mat(u, w, w, v)
    for r, p in zip(mul(c, z), b):
        r.check(d*p)
    numerator = tuple(d*p.d(1)-d.d(1)*p for p in z)
    for r, p in zip(mul(mul(tr(c), c), numerator), I):
        r.check(d*d*p, N-1)


def area_tests():
    t = P({(1, 0): 1})
    for j in range(-1, 3):
        k = j*(1 - t + 2*t*t)
        a = 1+j*t-t*t
        b = j-2*t+(1+j)*t*t
        gram = a*a.swapped() + b*b.swapped()
        h = mat(k+a, b, b, k-a)
        c = fundamental(h, False)
        e = fundamental(h, True)
        p = reconstruct(c, e, k, gram, False)
        q = reconstruct(c, e, k, gram, True)
        axes(c, e)
    print(f"4 profiles: parallel Gram through degree {p}, point source through {q}")
    print(f"4 controlled area histories: transfer identities through degree {N-1}")


def analytic_pair():
    # Three terms suffice in sqrt(1 - t^4/9) through degree 11.
    radius = P({(1, 0): 1, (5, 0): -F(1, 18), (9, 0): -F(1, 648)})
    alpha = P({(3, 0): -F(1, 3)})
    expected = P({(4*i, 0): F(-1, 6)**i/factorial(i) for i in range(3)})
    for omega in range(4):
        c = P({(i, 0): F((-1)**(i//2)*omega**i, factorial(i))
               for i in range(0, N+1, 2)})
        s = P({(i, 0): F((-1)**(i//2)*omega**i, factorial(i))
               for i in range(1, N+1, 2)})
        p, q = (w.d(1)+2*alpha*w for w in (radius*c, radius*s))
        assert p.c[0, 0] == 1 and q.c.get((1, 0), 0) == 2*omega
        det(fundamental(mat(p, q, q, -p), False)).check(expected)
    print(f"4 polarization speeds: common exponential area through degree {N}")


def transfer_test():
    # Discrete illustration of the reflection argument, not a smooth metric.
    # A scalar kick of strength a maps (y,y') to (y,y'+a*y).
    drift = mat(1, 1, 0, 1)

    def run(a, b):
        t = I
        for i, strength in enumerate((a, b, -b, -a)):
            if i:
                t = mul(drift, t)
            t = mul(mat(1, 0, strength, 1), t)
        return t

    for i in range(1, 26):
        b = F(i, 37)
        a = b/(b*b-3)
        f = run(a, b)
        det(f).check(1)
        assert f[2].c
        for x, y in zip(f, run(-a, -b)):
            x.check(y)
    print("25 nontrivial reflection-symmetric transfers of opposite kick trains")



def moment_test():
    # Polynomial third derivatives illustrate the same three zero moments
    # used for a smooth bump. Integrate the linearized transfer exactly.
    t = P({(1, 0): 1})
    one = P(1)
    directions = (mat(1, 0, 0, -1), mat(0, 1, 1, 0))
    for n in range(3, 6):
        b = one
        for _ in range(n):
            b = b*t*(one-t)
        r = b.d(3)
        assert r.c
        for m in (one, t, t*t):
            assert sum(a/(i+1) for (i, j), a in (m*r).c.items()) == 0
        for x, y in ((0, 0), (1, 0), (0, 1), (1, 1)):
            k = mat(x*x, x*y, x*y, y*y)
            j0 = add(I, tuple(t*v for v in k))
            for h in directions:
                prod = mul(h, j0)
                adj = (j0[3], -j0[1], -j0[2], j0[0])
                z = mul(adj, prod)
                (z[0]+z[3]).check(0)
    print("9 vanishing moments and 24 trace-free determinant cancellations")


def auxiliary_test():
    from itertools import product

    def rhs(x, h):
        d, b, c, y, z = x
        u, v = h
        return (b, c, -4*(u*y+v*z), d*u, d*v)

    def reflect(x):
        return (*x[:-1], -x[-1])

    cases = 0
    for x in product(range(-1, 2), repeat=5):
        d, b, c, y, z = x
        grad = (-2*c, 2*b, -2*d, -8*y, -8*z)
        for h in product(range(-1, 2), repeat=2):
            v = rhs(x, h)
            assert sum(a*t for a, t in zip(grad, v)) == 0
            assert reflect(v) == rhs(reflect(x), reflect(h))
            cases += 1
    print(f"Quadratic invariant and reflection: {cases} exact tests")


if __name__ == '__main__':
    area_tests()
    analytic_pair()
    transfer_test()
    moment_test()
    auxiliary_test()
