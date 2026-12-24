"""Exact interval proof for a pair of winding numbers 2 and 1."""
from math import isqrt

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

B = 10**40


class I:
    """Closed intervals with directed rounding at a fixed power of ten."""
    def __init__(self, x, y=None):
        self.l, self.h = (x*B, x*B) if y is None else (x, y)
        assert isinstance(self.l, int) and isinstance(self.h, int) and self.l <= self.h

    @staticmethod
    def box(x):
        return x if isinstance(x, I) else I(x)

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, x):
        x = I.box(x)
        return I(self.l+x.l, self.h+x.h)

    __radd__ = __add__

    def __sub__(self, x):
        return self+(-x)

    def __rsub__(self, x):
        return (-self)+x

    def __mul__(self, x):
        x = I.box(x)
        a = [u*v for u in (self.l, self.h) for v in (x.l, x.h)]
        return I(min(a)//B, -(-max(a)//B))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = I.box(x)
        assert x.h < 0 or x.l > 0
        return self * I(B*B//x.h, -((-B*B)//x.l))

    def sqrt(self):
        assert self.l > 0
        return I(isqrt(self.l*B), isqrt(self.h*B)+1)

    def bound(self):
        return max(abs(self.l), abs(self.h))


class D:
    """Interval value and one partial derivative."""
    def __init__(self, v, d=0):
        self.v, self.d = I.box(v), I.box(d)

    @staticmethod
    def box(x):
        return x if isinstance(x, D) else D(x)

    def __neg__(self):
        return D(-self.v, -self.d)

    def __add__(self, x):
        x = D.box(x)
        return D(self.v+x.v, self.d+x.d)

    __radd__ = __add__

    def __sub__(self, x):
        return self+(-x)

    def __rsub__(self, x):
        return (-self)+x

    def __mul__(self, x):
        x = D.box(x)
        return D(self.v*x.v, self.v*x.d+self.d*x.v)

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = D.box(x)
        v = self.v/x.v
        return D(v, (self.d-v*x.d)/x.v)

    def sqrt(self):
        v = self.v.sqrt()
        return D(v, self.d/(2*v))


def calc(k, e, sqrt):
    # Keep the exact arithmetic type of k (interval or interval derivative).
    p = (0 * k + 3) / 5
    (A, B, r) = (p * p + p - 1, p * p + 3 * p + 1, p + 2)

    def data(e):
        return ((1 - k * A - p * e) / 2, (k - 1 + e) / 2, (k * B - 1 - r * e) / 2)
    (plus, minus) = (data(e), data(-e))
    t = (minus[2] - plus[2] / 4) / e
    K = minus[1] + minus[2] / t

    def vals(data, t):
        (a, b, d) = data
        C = 2 * sqrt(a * b * d / t)
        rho = (a + 2 * b + d + a * (2 * b + d) + b * b + 2 * b * d) / 2
        (U, V) = ((a + b) * (1 + b + d), (a + d) * (1 + 2 * b))

        def vel(x, y):
            (db, dd) = (C - 2 * x * b, -t * C - 2 * y * d)
            da = (-4 * x * U - 2 * y * V - 2 * (1 + a + b + d) * db - (1 + a + 2 * b) * dd) / (1 + 2 * b + d)
            dU = (da + db) * (1 + b + d) + (a + b) * (db + dd)
            dV = (da + dd) * (1 + 2 * b) + 2 * (a + d) * db
            return (da, db, dd, dU, dV)

        def acc(x, y, dx, dy):
            (da, db, dd, dU, dV) = vel(x, y)
            dC = C * (da / a + db / b + dd / d - 2 * x + 2 * y) / 2
            ddb = dC - 2 * dx * b - 2 * x * db
            ddd = -t * (dC + 2 * (x - y) * C) - 2 * dy * d - 2 * y * dd
            ddrho = -2 * dx * U - 2 * x * dU - dy * V - y * dV
            dda = (2 * ddrho - 2 * (1 + a + b + d) * ddb - (1 + a + 2 * b) * ddd - 2 * (da + db + dd) * db - (da + 2 * db) * dd - (2 * db + dd) * da) / (1 + 2 * b + d)
            ddU = (dda + ddb) * (1 + b + d) + 2 * (da + db) * (db + dd) + (a + b) * (ddb + ddd)
            ddV = (dda + ddd) * (1 + 2 * b) + 4 * (da + dd) * db + 2 * (a + d) * ddb
            return (ddU, ddV)
        return (rho, U, V, vel, acc)
    (rho, U, V, up, up2) = vals(plus, 4 * t)
    (_, _, _, um, um2) = vals(minus, t)

    def residual(x, y):
        return tuple((a - b for (a, b) in zip(up(x, y)[3:], um(x, y)[3:])))
    (f, g) = residual(0, 0)
    (a, c) = residual(1, 0)
    a -= f
    c -= g
    (b, d) = residual(0, 1)
    b -= f
    d -= g
    det = a * d - b * c
    (x, y) = ((b * g - d * f) / det, (c * f - a * g) / det)
    lam = (K + x * x + 2 * x * y) / rho
    dx = x * (y - x) - lam * V / 2
    dy = K + x * x - y * y - lam * (U - V / 2)
    return (tuple((a - b for (a, b) in zip(up2(x, y, dx, dy), um2(x, y, dx, dy)))), [plus, minus, t, K, det, x, y, lam])


def map_check(k,e):
    (u,v), (plus,minus,t,K,det,x,y,lam) = calc(k,e,D.sqrt)
    for a,b,d in (plus,minus):
        assert a.v.l > 0 and a.v.h < B and b.v.l > 0 and d.v.l > 0
    assert det.v.h < 0 and t.v.l > 0 and K.v.l > 0 and lam.v.l > 0
    return ((-31792*u-29551*v)/1000000, (45060*u+19484*v)/1000000)


k = 211016499841736922479 * 10**20
e = 76393278658979559895 * 10**20
r = 10**28
kbox, ebox = I(k-r,k+r), I(e-r,e+r)
mid = map_check(D(I(k,k)),D(I(e,e)))
col1 = map_check(D(kbox,1),D(ebox))
col2 = map_check(D(kbox),D(ebox,1))
for i in (0,1):
    assert mid[i].v.bound() < r//100
    norm = (I(1-i)-col1[i].d).bound() + (I(i)-col2[i].d).bound()
    assert norm < B//10
assert -31792*19484 + 29551*45060 != 0
print("PASS. The fixed point lies in the radius 10^(-12) box.")


class Jet:
    """Taylor coefficients through degree three on the entire parameter box."""

    def __init__(self, v):
        self.c = v if isinstance(v, list) else [I.box(v), I(0), I(0), I(0)]

    @staticmethod
    def jet(x):
        return x if isinstance(x, Jet) else Jet(x)

    def __add__(self, b):
        return Jet([x + y for (x, y) in zip(self.c, Jet.jet(b).c)])
    __radd__ = __add__

    def __neg__(self):
        return Jet([-x for x in self.c])

    def __sub__(self, b):
        return self + -b

    def __rsub__(self, b):
        return b + -self

    def __mul__(self, b):
        bc = Jet.jet(b).c
        return Jet([sum((self.c[j] * bc[i - j] for j in range(i + 1))) for i in range(4)])
    __rmul__ = __mul__

    def __truediv__(self, b):
        bc = Jet.jet(b).c
        out = []
        for i in range(4):
            out.append((self.c[i] - sum((out[j] * bc[i - j] for j in range(i)))) / bc[0])
        return Jet(out)

    def sqrt(self):
        out = [self.c[0].sqrt()]
        for i in range(1, 4):
            out.append((self.c[i] - sum((out[j] * out[i - j] for j in range(1, i)))) / (2 * out[0]))
        return Jet(out)

def higher(data, t, K, x, y, lam):
    # T is the winding-dependent ratio, h is spatial curvature K.
    (a, b, d, T, h, X, Y, g) = [Jet(z) for z in [*data, t, K, x, y, lam]]
    for i in range(4):
        (U, V) = ((a + b) * (1 + b + d), (a + d) * (1 + 2 * b))
        if i == 3:
            return (U.c, V.c)
        C = 2 * (a * b * d / T).sqrt()
        (db, dd) = (C - 2 * X * b, -T * C - 2 * Y * d)
        da = (-4 * X * U - 2 * Y * V - 2 * (1 + a + b + d) * db - (1 + a + 2 * b) * dd) / (1 + 2 * b + d)
        dx = X * (Y - X) - g * V / 2
        dy = h + X * X - Y * Y - g * (U - V / 2)
        for (var, der) in ((a, da), (b, db), (d, dd), (T, 2 * (X - Y) * T), (h, -2 * X * h), (X, dx), (Y, dy)):
            var.c[i + 1] = der.c[i] / (i + 1)


(residual, (plus, minus, t, K, det, x, y, lam)) = calc(kbox, ebox, I.sqrt)
A = higher(plus, 4 * t, K, x, y, lam)
B0 = higher(minus, t, K, x, y, lam)
for low, u, v, check in zip((-637, 891), A, B0, residual):
    # Independent recurrence and direct differentiation must enclose a common result.
    for i in (0, 1, 2):
        diff = u[i] - v[i]
        assert diff.l <= 0 <= diff.h
    gap = 2 * (u[2] - v[2])
    assert gap.l <= check.h and gap.h >= check.l
    z = 6 * (u[3] - v[3])
    assert low * B < z.l <= z.h < (low + 1) * B
    print("Third derivative gap strictly between", low, "and", low + 1)
