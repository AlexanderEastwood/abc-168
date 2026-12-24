"""Check four- and five-sample certificates by exact arithmetic in Q(sqrt(2))."""
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise SystemExit("Run without -O for the assertions.")


class Jet:
    """a^i b^j sqrt(2)^k, i+j <= 7, k = 0 or 1, rational coefficients."""

    def __init__(self, x=0):
        if isinstance(x, dict):
            self.data = {k: v for k, v in x.items() if v}
        else:
            self.data = {(0, 0, 0): F(x)} if x else {}

    def __add__(self, other):
        d = self.data.copy()
        if not isinstance(other, Jet):
            other = Jet(other)
        for k, v in other.data.items():
            d[k] = d.get(k, 0) + v
        return Jet(d)

    __radd__ = __add__

    def __mul__(self, other):
        if not isinstance(other, Jet):
            if not isinstance(other, (int, F)):
                return NotImplemented
            return Jet({k: v*other for k, v in self.data.items()})
        d = {}
        for (i, j, k), x in self.data.items():
            for (l, m, n), y in other.data.items():
                if i+j+l+m <= 7:
                    key = (i+l, j+m, k ^ n)
                    d[key] = d.get(key, 0) + (2 if k*n else 1)*x*y
        return Jet(d)

    __rmul__ = __mul__

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __pow__(self, n):
        if n == 0:
            return Jet(1)
        if n == 1:
            return self
        s = self ** (n//2)
        return s*s if n % 2 == 0 else s*s*self

    def invert(self, shift, degree):
        # Homogeneous part of the inverse of D+shift for D=3a d_a + 17b d_b.
        return Jet({(i, j, k): v/(3*i+17*j+shift)
                    for (i, j, k), v in self.data.items() if i+j == degree})

    def coeff(self, i, j):
        return tuple(self.data.get((i, j, k), F(0)) for k in (0, 1))


root = Jet({(0, 0, 1): F(1)})
a, b = Jet({(1, 0, 0): F(1)}), Jet({(0, 1, 0): F(1)})
half, quarter = F(1, 2), F(1, 4)


def harmonic_jet():
    # Signed amplitudes i*a, i*b and frequencies 2 sqrt(2), -12 sqrt(2).
    # U=u/t, W=w, H=twv, P=(X,iY)/t, R=parallel rotation of shear.
    # r1,r2 are spatial exponentials. t*c=i*C, t*A=(K,i*Q).
    U, W, H, X, Y, R, r1, r2 = map(Jet, (1, 1, 0, 0, 0, 1, 1, 1))
    k, l = 2*root, -12*root
    for degree in range(1, 8):
        f, g = a*r1*(U**2), b*r2*(U**16)
        fu, gu = 2*a*r1*U, 16*b*r2*(U**15)
        C, K, Q = f+g, k*f+l*g, 3*f+17*g
        Ku, Qu = k*fu+l*gu, 3*fu+17*gu
        # Update H first, then W,U. Terms C,K,Q use only lower degrees
        # of the unknown functions since f and g already contain a or b.
        H += (quarter*(H**2-(W*C)**2)+half*(X**2-Y**2)
              + W*(K*X-Q*Y)).invert(-1, degree)
        W += (half*W*H).invert(0, degree)
        U += W.invert(1, degree)
        X += (-(W**2)*Ku-half*W*H*K-half*(W**2)*C*Q-W*C*Y).invert(-1, degree)
        Y += (-(W**2)*Qu-half*W*H*Q-half*(W**2)*C*K-W*C*X).invert(-1, degree)
        R += (-W*C*R).invert(0, degree)
        r1 += (r1*(3*X-k*Y)).invert(0, degree)
        r2 += (r2*(17*X-l*Y)).invert(0, degree)

    hs = (3-k)**2*f + (17-l)**2*g
    hu = (3-k)**2*fu + (17-l)**2*gu
    Z = R*(-half*(W**2*hu+half*W*H*hs)
           + quarter*W**2*((Q-K)**2+C*hs)
           + quarter*(X-Y-W*(Q-K))**2-half*W*(Q-K)*(X-Y))
    return Z


def cross(q, k, p, l):
    t, u, det = q-k, p-l, q*l-k*p
    return (-quarter*(t-u)**2
            - half*(F(q-1, p)*t**2*(1+det)+F(p-1, q)*u**2*(1-det)))


Z = harmonic_jet()
k, l = 2*root, -12*root
assert Z.coeff(1, 0) == (-((3-k)**2)).coeff(0, 0)
assert Z.coeff(0, 1) == (-8*(17-l)**2).coeff(0, 0)
assert Z.coeff(1, 1) == (-cross(3, k, 17, l)).coeff(0, 0)
A, ay = cross(3, k, 3, -k).coeff(0, 0)
B = 2*cross(3, k, 17, -l).coeff(0, 0)[0]
C, cy = cross(17, l, 17, -l).coeff(0, 0)
assert ay == cy == 0 and (A, B, C) == (F(-634, 3), F(-610760, 51), F(-5340976, 17))
assert A < 0 and 4*A*C > B**2
print("PASS exact linear and quadratic checks of the bivariate tidal jet")

# The characteristic-zero matrices below have entries in Q(sqrt(2)).
# Nonzero maximal minors after reduction certify full rank before reduction.
prime, radical = 3137, 842
assert all(prime % i for i in range(2, isqrt(prime)+1))
assert radical**2 % prime == 2


def mod(x):
    return x.numerator*pow(x.denominator, -1, prime) % prime


def rank(rows, width):
    pivots = {}
    for row in rows:
        assert len(row) == width
        for i in range(width):
            if not row[i]:
                continue
            if i not in pivots:
                z = pow(row[i], -1, prime)
                pivots[i] = [(z*a) % prime for a in row[i:]]
                break
            k = row[i]
            row[i:] = [(x-k*y) % prime for x, y in zip(row[i:], pivots[i])]
        if len(pivots) == width:
            break
    return len(pivots)


def eliminate(rows, count):
    # Row-reduce the first 'count' columns to I above a zero block.
    for j in range(count):
        z = pow(rows[j][j], -1, prime)
        rows[j] = [(x*z) % prime for x in rows[j]]
        for i in range(len(rows)):
            if i != j:
                z = rows[i][j]
                rows[i] = [(x-y*z) % prime for x, y in zip(rows[i], rows[j])]
    assert all(row[:count] == [int(i == j) for j in range(count)]
               for i, row in enumerate(rows))
    return [row[count:] for row in rows]


def minor(f, g, divided):
    # Affine coordinates X=b/a, Y=d/c on two projective lines.
    # Degrees retained in each variable include all boundary coefficients.
    p = {}
    for i in range(8):
        for j in range(8):
            if not divided:
                p[i, j] = (f[i]*g[j]+g[i]*f[j]) % prime
            elif i > j:
                # (X^i Y^j - Y^i X^j)/(X-Y)
                scalar = f[i]*g[j]-f[j]*g[i]
                for k in range(i-j):
                    key = (i-k-1, j+k)
                    p[key] = (p.get(key, 0)+scalar) % prime
    return p


def products(polys, degree):
    for d, p in polys:
        for i in range(degree+1-d):
            for j in range(degree+1-d):
                row = [0]*(degree+1)**2
                for (k, l), v in p.items():
                    row[(i+k)*(degree+1)+j+l] = v
                yield row


real, imag = [], []
for j in range(8):
    x, y = Z.coeff(7-j, j)
    real.append(mod(2*y)*radical % prime)
    imag.append(mod(2*x))

# Independent reference values from the Cartesian time series in check_ring.py.
# For amplitude multiplier w^z (w=212), the only total degrees at weight
# 21+14j are among 7,21,35. To recover each reference value, for z=0,1,2
# use check_ring.signal([(3,2*sign,I*w**z),(17,-12*sign,I*w**z)],117).
# Divide entry 19+14j by w**(7*z) in the prime field. Interpolate the
# three values as a quadratic in w**(14*z) and keep its constant term.
for sign, target in [(1, [606, 1655, 2364, 1722, 1625, 941, 1666, 1732]),
                     (-1, [403, 576, 2232, 610, 2288, 302, 2514, 1021])]:
    assert all((imag[j]+sign*real[j]-2*target[j]) % prime == 0 for j in range(8))
print("PASS all 16 signed degree-seven coefficients modulo", prime)


def certify(times):
    s = len(times)-4
    assert s in (0, 1)
    re, im = [], []
    for t in times:
        neutral = [pow(t, 99, prime)] if s else []
        re.append([mod(A)*t**6 % prime, mod(B)*t**20 % prime, mod(C)*t**34 % prime]
                  + neutral + [pow(t, 21+14*j, prime)*real[j] % prime for j in range(8)])
        im.append([pow(t, 20, prime)] + neutral
                  + [pow(t, 21+14*j, prime)*imag[j] % prime for j in range(8)])
    red = eliminate(re, 3+s)
    a, b, c = red[:3]
    R = red[-1]
    f = eliminate(im, 1+s)[1+s:]
    assert len(f) == 3

    # Off the diagonal, the six products must vanish at both directions.
    polys = [(6, minor(f[i], f[j], True)) for i in range(3) for j in range(i+1, 3)]
    polys += [(7, minor(fi, R, False)) for fi in f]
    off = rank(products(polys, 11), 144)
    assert off == 144

    # On the diagonal the tangent constraint gives a binary form of degree 9.
    tangent = [0]*10
    for j in range(8):
        tangent[j] = (tangent[j]+c[j]) % prime
        tangent[j+1] = (tangent[j+1]-2*b[j]) % prime
        tangent[j+2] = (tangent[j+2]+a[j]) % prime
    rows = [[0]*i+R+[0]*(8-i) for i in range(9)]
    rows += [[0]*i+tangent+[0]*(6-i) for i in range(7)]
    diag = rank(rows, 16)
    assert diag == 16
    print("PASS modes", 2+s, "fractions", times, "/", max(times),
          "ranks", off, "of 144 and", diag, "of 16")


certify([1, 2, 3, 4])
certify([1, 2, 3, 4, 5])


# x=(ia,ib), y=(-ic,-id), x dominating. Measure real twice, 2i times imaginary.
# Q11=ac, Q12=ad, Q21=bc, Q22=bd.
# Real map doubled rows [2Aa t^6+B b t^20, B a t^20+2C b t^34], real
# Imag x2i [−E b t^20,E a t^20], imag
E = mod(2*cross(3, k, 17, -l).coeff(0, 0)[1])*radical % prime
assert E


def polyadd(x, y, w=1):
    return [(a+w*b) % prime for a, b in zip(x, y)]


def mul(x, y):
    p = [0]*(len(x)+len(y)-1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            p[i+j] = (p[i+j]+a*b) % prime
    return p


def real_row(t):
    return [[mod(2*A)*t**6, mod(B)*t**20], [mod(B)*t**20, mod(2*C)*t**34],
            [(r*t**(21+14*j)) % prime for j, r in enumerate(real)]]


def pair(x, y):
    return polyadd(mul(x[0], y[1]), mul(x[1], y[0]), -1)


i0 = [[0, -E], [E, 0], imag]
a1, a2 = real_row(1), real_row(2)
f = [(d*(2**(1+14*j)-1)) % prime for j, d in enumerate(imag)]
g = polyadd(mul(pair(a1, a2), imag),
            polyadd(mul(pair(a2, i0), a1[2]), mul(pair(i0, a1), a2[2])))
rows = [[0]*i+f+[0]*(8-i) for i in range(9)]
rows += [[0]*i+g+[0]*(6-i) for i in range(7)]
assert rank(rows, 16) == 16
# H=0 forces Q symmetric, A Q11+B Q12 u+C Q22 u^2 vanishes at u=1,2^14.
# A rank-one solution would force B^2 2^14 = A C(1+2^14)^2.
assert (mod(B)**2*2**14-mod(A)*mod(C)*(1+2**14)**2) % prime
print("PASS two-time complexified leading zero test with Sylvester rank 16")
