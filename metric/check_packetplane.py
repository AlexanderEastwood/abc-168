"""Exact certificate and calculator for icosahedral B packets. Python 3.9+."""
from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache
import sys


class Q:
    """a + b sqrt(5), exact and ordered."""

    def __init__(self, a, b=0):
        self.a, self.b = F(a), F(b)

    def __add__(self, z):
        if isinstance(z, Q):
            return Q(self.a + z.a, self.b + z.b)
        return Q(self.a + z, self.b)

    __radd__ = __add__

    def __neg__(self):
        return Q(-self.a, -self.b)

    def __sub__(self, z):
        return self + (-z)

    def __rsub__(self, z):
        return z + (-self)

    def __mul__(self, z):
        if isinstance(z, Q):
            return Q(self.a*z.a + 5*self.b*z.b, self.a*z.b + self.b*z.a)
        return Q(self.a*z, self.b*z)

    __rmul__ = __mul__

    def __truediv__(self, z):
        if isinstance(z, Q):
            return self * (Q(z.a, -z.b)/(z.a*z.a-5*z.b*z.b))
        return Q(self.a/z, self.b/z)

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        if not n:
            return Q(1)
        x = self ** (n//2)
        return x*x*self if n % 2 else x*x

    def __eq__(self, z):
        return (self-z).a == 0 and (self-z).b == 0

    def __lt__(self, z):
        x = z-self
        a, b = x.a, x.b
        if b == 0:
            return a > 0
        if b > 0:
            return a >= 0 or a*a < 5*b*b
        return a > 0 and a*a > 5*b*b

    def __le__(self, z):
        return not self > z

    def __gt__(self, z):
        return -self < -z

    def __ge__(self, z):
        return not self < z

    def __str__(self):
        if not self.b:
            return str(self.a)
        return str(self.a) + ('+' if self.b > 0 else '') + str(self.b) + '*sqrt(5)'


s = Q(0, 1)
t = (s-1)/2
R = (5+s)/10                      # r^2
u, v = (3-s)/2, (5-s)/2
w, z = (3+s)/2, (5+s)/2
h, g = 5*t, (3*s-5)/2
# x,y are simultaneous eigenvalues divided by r^(j mod 2).
DATA = {
    0: [(-s, s, 3), (s, -s, 3), (Q(-1), Q(-1), 5), (Q(5), Q(5), 1)],
    1: [(-s, v, 6), (g, -z, 4), (Q(5), h, 2)],
    2: [(-s, s, 4), (-u, -w, 5), (z, v, 3)],
    3: [(-h, Q(5), 2), (-v, -s, 6), (z, g, 4)],
    4: [(-s, s, 4), (-v, -z, 3), (w, u, 5)],
}


def spectrum(j):
    j %= 20
    j = min(j, 20-j)
    if j > 5:
        return [(-a, -b, l) for a, b, l in DATA[10-j]]
    return DATA.get(j)


def check_algebra():
    # Phases in units of pi/10, upper index i+2, lower index i+7.
    edges = [{}, {}]

    def link(b, i, j, a):
        assert i != j and (i, j) not in edges[b]
        edges[b][i, j] = a
        edges[b][j, i] = -a

    for i in range(5):
        link(0, 0, 2+i, 0)
        link(0, 1, 7+i, 0)
        link(1, 0, 7+i, 10-4*i)
        link(1, 1, 2+i, 4*i)
        for b in (0, 1):
            link(b, 2+i, 2+(i+1+b) % 5, 1)
            link(b, 7+i, 7+(i+1+b) % 5, -1)
            for e in (-1, 1):
                link(b, 2+i, 7+(i+(2-b)*e) % 5, (1+2*b)*e-4*i)
    A, B = edges
    assert len(A) == len(B) == 60 and A.keys().isdisjoint(B)
    # Every entry is an integer sum of powers of a primitive 20th root.
    def zero(powers):
        a = [0]*20
        for power, count in powers:
            a[power % 20] += count
        for j in range(19, 7, -1):  # Phi_20 = x^8-x^6+x^4-x^2+1
            for offset, sign in [(2, 1), (4, -1), (6, 1), (8, -1)]:
                a[j-offset] += sign*a[j]
        assert not any(a[:8])

    def walk(C, D, i, j):
        return [C[i, l]+D[l, j] for l in range(12) if (i, l) in C and (l, j) in D]

    for i, j in product(range(12), repeat=2):
        for b, C in enumerate(edges):
            lhs = walk(C, C, i, j)
            rhs = [0]*5 if i == j else []
            for f, D in enumerate(edges):
                if (i, j) in D:
                    rhs += [D[i, j]+10*b*f+e*(1+2*b) for e in (-1, 1)]
            # Multiset equality proves both identities simultaneously for all powers.
            assert sorted(a % 20 for a in lhs) == sorted(a % 20 for a in rhs)
        for power in (5, 15):
            zero([(power*a, 1) for a in walk(A, B, i, j)+walk(B, A, i, j)])
    # C_j = 2 cos(j*pi/10) / r^(j mod 2)
    C = [Q(2), s]
    for j in range(2, 61):
        C.append(C[1]*C[-1]*(R if j % 2 == 0 else 1)-C[-2])
    assert C[20:40] == C[:20] == C[40:60]
    for j in range(20):
        rows = spectrum(j)
        if not rows:
            assert C[j] == C[3*j] == 0 and j in (5, 15)
            continue
        e = R**(j % 2)
        assert C[j] != 0
        for x, y, l in rows:
            assert e*x*x == 5+e*C[j]*(x+y)
            assert e*y*y == 5+e*C[3*j]*(x+(-1)**j*y)
            assert Q(x.a, -x.b)*t**(j % 2) == y
            assert Q(y.a, -y.b)*t**(j % 2) == (-1)**j*x
            assert l > 0
        for a, b in combinations(rows, 2):
            assert a[0] != b[0]
        for n, value in enumerate([Q(1), Q(0), Q(5)/e, 5*C[j]/e]):
            assert sum(l*x**n for x, y, l in rows) == 12*value
    print('All 20 phase classes verified. 18 commuting spectra, 2 anticommuting disks.')


def dot(x, y):
    return x[0]*y[0]+x[1]*y[1]


def sub(x, y):
    return (x[0]-y[0], x[1]-y[1])


def scale(b, x):
    return (x[0]*b, x[1]*b)


def normals(poly):
    for x, y in combinations(poly, 2):
        a, b = sub(x, y)
        yield (-b, a)
        yield (b, -a)


def support(poly, n):
    return max(dot(x, n) for x in poly)


@lru_cache(None)
def failure(j):
    # Intersection of half-planes in coordinates divided by r^(j mod 2).
    rows = spectrum(j)
    if not rows:
        return None
    offset = Q(-1)/R**(j % 2)
    vertices = []
    for (a, b, _), (c, d, _) in combinations(rows, 2):
        det = a*d-b*c
        if det == 0:
            continue
        x = scale(offset/det, (d-b, a-c))
        if x not in vertices and all(dot(x, row) >= offset for row in rows):
            vertices.append(x)
    assert len(vertices) >= 3
    return vertices


def to_polygon(a, poly, radius2):
    if all(x == poly[0] for x in poly):
        b = sub(a, poly[0])
        return dot(b, b) <= radius2
    if all(dot(a, n) <= support(poly, n) for n in normals(poly)):
        return True
    for x, y in combinations(poly, 2):
        b, d = sub(a, x), sub(y, x)
        den = dot(d, d)
        if den != 0:
            b = sub(b, scale(min(Q(1), max(Q(0), dot(b, d)/den)), d))
        if dot(b, b) <= radius2:
            return True
    return False


def problem(m, k):
    """Return exact p in Q(sqrt(5)), or a function testing p in [0,1]."""
    assert m >= 1 and k >= 1
    l, j = m % 2, m+k
    a = scale(R**(m//2), (Q(1), t**m))
    b = t**k
    Y = failure(m % 20)
    S = spectrum(j)
    X = [scale(R**((k+j % 2-l)//2)/5, (x, b*y)) for x, y, _ in S] if S else None
    if X and Y:
        p = Q(1)
        for poly in (X, Y):
            for n in normals(poly):
                u, v, w = support(Y, n), support(X, n), dot(a, n)
                assert u >= v and u >= w
                if w > v:
                    p = min(p, (u-w)/(u-v))
        assert p.b == 0
        return p
    if X:
        return lambda p: to_polygon(a, [scale(p, x) for x in X], Q((1-p)**2)/(5*R**l))
    if Y:
        return lambda p: to_polygon((a[0], a[1]/b),
                                    [scale(1-p, (x, y/b)) for x, y in Y],
                                    p*p*R**(k-l)/5)
    # Both round. Normalize the larger disk to radius one.
    U, V = 5*R**m, 5*(R*t*t)**m
    c, d = R**k, (R*t*t)**k

    def feasible(p):
        if p == 0:
            return True
        if p == 1:
            return U/c+V/d <= 1
        disc, B, C = discriminant(m, k, p)
        return not (disc > 0 and (B > 0 or C > 0))

    return feasible


def evaluate(m, k, bits=28):
    assert bits >= 0
    test = problem(m, k)
    if isinstance(test, Q):
        return str(test)
    lo, hi = F(0), F(1)
    if test(hi):
        return '1'
    for _ in range(bits):
        z = (lo+hi)/2
        if test(z):
            lo = z
        else:
            hi = z
    return '[' + str(lo) + ', ' + str(hi) + ']'


def discriminant(m, k, p):
    U, V = 5*R**m, 5*(R*t*t)**m
    c, d = R**k, (R*t*t)**k
    x, y = p*p, (1-p)**2
    A, B, C, D = Q(-x), U+V-x*(c+d)-y, U*d+V*c-x*c*d-y*(c+d), -y*c*d
    disc = B*B*C*C-4*A*C**3-4*B**3*D-27*A*A*D*D+18*A*B*C*D
    assert B.b == C.b == D.b == disc.b == 0
    return disc.a, B.a, C.a


def sharp_examples():
    from math import isqrt
    # For 15 -> 15 the same vertex is nearest for all positive p.
    a = scale(R**7, (Q(1), t**15))
    X = [scale(R**7/5, (x, y*t**15)) for x, y, _ in spectrum(30)]
    x = X[0]
    for n in (a, sub(a, x)):
        assert dot(x, n) == support(X, n)
    H = 5*R
    assert [78125*c for c in (H*dot(x, x)-1, 2-2*H*dot(a, x), H*dot(a, a)-1)] == [
        -77515, 153522, -75075]
    delta = 153522**2-4*77515*75075
    assert 0 < delta and isqrt(delta)**2 != delta
    print('15 -> 15: quadratic discriminant', delta, 'is not square.')

    # Degree <= 8 in p. Check nine distinct points after reduction mod 37.
    prime = 37
    poly = [22, 3, 10, 30, 31, 2, 26, 1, 33]
    factor = None
    for i in range(9):
        value = discriminant(15, 20, F(i))[0]
        a = value.numerator*pow(value.denominator, -1, prime) % prime
        b = sum(c*i**l for l, c in enumerate(poly)) % prime
        if factor is None:
            factor = a*pow(b, -1, prime) % prime
            assert factor != 0
        assert (a-factor*b) % prime == 0

    def rem(a, b):
        a = [x % prime for x in a]
        while a and a[-1] == 0:
            a.pop()
        while len(a) >= len(b):
            c = a[-1]*pow(b[-1], -1, prime)
            for i in range(1, len(b)+1):
                a[-i] = (a[-i]-c*b[-i]) % prime
            while a and a[-1] == 0:
                a.pop()
        return a

    def multiply(a, b):
        c = [0]*(len(a)+len(b))
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                c[i+j] += x*y
        return rem(c, poly)

    def fourth(x):
        y, e = [1], prime**4
        while e:
            if e % 2:
                y = multiply(y, x)
            x = multiply(x, x)
            e //= 2
        return y

    y = fourth([0, 1])
    assert fourth(y) == [0, 1]
    y[1] -= 1
    a, b = poly, rem(y, poly)
    while b:
        a, b = b, rem(a, b)
    assert len(a) == 1
    print('15 -> 20: degree-eight discriminant irreducible mod 37.')


def mixed_checks():
    # Saturate the dimension upper bound at the three minimal count pairs.
    for a, b in [(11, 0), (5, 1), (3, 2)]:
        m = a+b
        vals = [1+R**((m+1)//2)*(x+y*t**m) for x,y,_ in spectrum(a-b)]
        assert min(vals) == (F(7,25) if b == 0 else F(1,5))
    # (3,2) -> (2,3), all vectors divided by r as in problem().
    a = scale(R**2, (Q(1), t**5))
    X = [scale(R**2/5, (x,y*t**5)) for x,y,_ in spectrum(2)]
    n = scale(R, (s,-v))
    assert dot(n,a) == F(4,5)
    assert support(X,n) == dot(n,X[2]) == F(3,5)
    assert support(failure(1),n) == 1
    y = sub(scale(2,a), X[2])
    assert [1+R*dot(y,row) for row in spectrum(1)] == [0,F(6,5),F(18,5)]
    print('Mixed inputs: ranks at (11,0), (5,1), (3,2) are 12. Reversal at (3,2): 1/2.')


def main():
    check_algebra()
    sharp_examples()
    mixed_checks()
    for m, k in product(range(1, 11), range(1, 12)):
        expected = F(0)
        if m in (6, 7) and k == 1:
            expected = F(3, 5)
        if m == 8 and k <= 2:
            expected = F(4, 5)
        if m == 9 and k <= 4:
            expected = F(1) if k == 1 else F(9, 10)
        if m == 10 and k <= 10:
            expected = F(1)
        p = problem(m, k)
        if isinstance(p, Q):
            assert p == expected, (m, k)
        else:
            assert p(expected), (m, k)
            assert expected == 1 or not p(expected+F(1, 2**30)), (m, k)
    print('110 packet comparisons through ten inputs. Disk tests use a 2^-30 upper gap.')
    assert problem(11, 11) == F(7, 12)
    assert problem(22, 22) == F(7315, 7552)
    for m, k in [(11, 11), (22, 22), (12, 12), (11, 14), (15, 15), (15, 20), (25, 20)]:
        print(f'{m} -> {k}: {evaluate(m, k)}')


if __name__ == '__main__':
    if not __debug__ or sys.version_info < (3, 9):
        raise SystemExit('Use Python 3.9+ without -O.')
    if len(sys.argv) == 1:
        main()
    else:
        usage = 'Supply positive input and output counts, optionally a nonnegative bit count.'
        if len(sys.argv) not in (3, 4) or not all(w.isdecimal() for w in sys.argv[1:]):
            raise SystemExit(usage)
        args = list(map(int, sys.argv[1:]))
        if min(args[:2]) < 1:
            raise SystemExit(usage)
        print(evaluate(*args))
