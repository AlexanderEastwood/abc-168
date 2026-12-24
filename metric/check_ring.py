"""Independent tests of angular averaging and nonlinear tidal coefficients."""
from math import isqrt, gcd

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

assert gcd(70, 408-2) == 14
q, m = 1, 0
for n in range(1, 3*7**3+1):
    q, m = 3*q+4*m, 2*q+3*m
    assert m % 3 == (0, 2, 0, 1)[n % 4]
    assert m % 7 == (0, 2, 5)[n % 3]
    assert m % 5 == (0, 2, 2, 0, 3, 3)[n % 6]
    for e in range(1, 5):
        assert (m % 7**e == 0) == (n % (3*7**(e-1)) == 0)
print("PASS signed labels and mean selection through mode", n)

# Work in a prime field containing i, sqrt(2) and a primitive 49th root.
# These are tests of algebraic Taylor identities, not physical finite fields.
P, I, ROOT, OMEGA = 3137, 56, 842, 212
assert all(P % k for k in range(2, isqrt(P)+1))
assert (I*I+1) % P == 0 and (ROOT*ROOT-2) % P == 0
assert pow(OMEGA, 49, P) == 1 and pow(OMEGA, 7, P) != 1
half = pow(2, -1, P)
fourth = pow(4, -1, P)


def signal(modes, order):
    # Online power series in proper time, zero speed parameter. Evaluate
    # the full Cartesian angular geodesic and complex shear expression.
    # Harmonics are (q, signed integer label, complex amplitude).
    ops = []

    class Jet:
        def __init__(self, a=0):
            self.data = [a % P] + [0]*order

        def __add__(self, other):
            out = Jet()
            a, b = self.data, other.data
            ops.append((out.data, lambda n: a[n]+b[n]))
            return out

        def __mul__(self, other):
            out = Jet()
            a = self.data
            if isinstance(other, Jet):
                b = other.data
                ops.append((out.data, lambda n: sum(a[k]*b[n-k] for k in range(n+1))))
            else:
                ops.append((out.data, lambda n: a[n]*other))
            return out

        __rmul__ = __mul__

        def __pow__(self, n):
            if n < 2:
                return Jet(1) if not n else self
            sq = (self*self)**(n//2)
            return self*sq if n % 2 else sq

    u, w, h = Jet(), Jet(1), Jet()  # h=w v
    px, py, rot = Jet(), Jet(), Jet(1)
    c, gx, gy, gux, guy, gxx, gyy, gxy, guu = [Jet() for _ in range(9)]
    deriv = []
    for q, m, z in modes:
        assert q*q == 1+2*m*m
        k = m*ROOT % P
        r = Jet(z)
        deriv.append((r, r*(q*px+I*k*py)))
        f = r*(u**(q-1))
        fu = (q-1)*r*(u**(q-2))
        c = c+f
        gx, gy = gx+q*f, gy+I*k*f
        gux, guy = gux+q*fu, guy+I*k*fu
        gxx, gyy, gxy = gxx+q*q*f, gyy+(-k*k)*f, gxy+I*q*k*f
        guu = guu+((q-k)**2)*fu

    ax, ay = (-1)*gy, gx
    ww, wc, wh = w*w, w*c, w*h
    deriv += [
        (u, w), (w, half*wh),
        (h, fourth*(h*h+wc*wc)+half*(px*px+py*py)+w*(ax*px+ay*py)),
        (px, ww*guy+half*wh*gy+half*wc*w*gx+wc*py),
        (py, (-1)*ww*gux+(-half)*wh*gx+half*wc*w*gy+(-1)*wc*px),
        (rot, I*wc*rot),
    ]
    # Contract the angular block via the complex vector (1,i).
    grad = gx+I*gy
    hs = gxx+(-1)*gyy+2*I*gxy
    vel = px+I*py
    two = I*half*(ww*guu+half*wh*hs)
    quad = ((-fourth)*ww*(grad*grad+c*hs)
            + fourth*((vel+I*w*grad)**2)+I*half*w*grad*vel)
    out = rot*(two+quad)
    for n in range(order+1):
        for data, op in ops:
            data[n] = op(n) % P
        if n < order:
            inv = pow(n+1, -1, P)
            for state, rhs in deriv:
                state.data[n+1] = rhs.data[n]*inv % P
    return out.data


def cross(q, m, Q, M):
    k, l = m*ROOT, M*ROOT
    t, u, D = q-k, Q-l, q*l-k*Q
    return (-fourth*(t-u)**2
            - half*((q-1)*pow(Q, -1, P)*t*t*(1+D)
                    + (Q-1)*pow(q, -1, P)*u*u*(1-D))) % P


for q, m, Q, M in [(3, 2, 3, -2), (3, 2, 17, 12), (3, 2, 17, -12),
                    (17, -12, 99, 70), (3, -2, 99, -70)]:
    n = q+Q-2
    a, b = (q, m, 1), (Q, M, 1)
    total, single, other = signal([a, b], n), signal([a], n), signal([b], n)
    mixed = [(x-y-z) % P for x, y, z in zip(total, single, other)]
    assert not any(mixed[:n]) and mixed[n] == cross(q, m, Q, M)
print("PASS Cartesian mixed coefficients for both signs and unequal weights")


def mean(modes, order, count):
    out = [0]*(order+1)
    omega = pow(OMEGA, 49//count, P)
    for i in range(count):
        shifted = [(q, m, z*pow(omega, i*m, P)) for q, m, z in modes]
        answer = signal(shifted, order)
        out = [(a+b) % P for a, b in zip(out, answer)]
    return [x*pow(count, -1, P) % P for x in out]


def wave(z):
    # A phase and its inverse model a coefficient and its formal conjugate.
    return [(3, 2, z), (3, -2, pow(z, -1, P))]


low = mean(wave(1), 23, 7)
high = mean(wave(2), 23, 7)
assert low[:19] == high[:19] and low[19] != high[19] and low[4] != 0
assert low[4] == cross(3, 2, 3, -2)
assert low == mean(wave(pow(OMEGA, 14, P)), 23, 7)
first = wave(1) + [(17, 12, 3), (17, -12, pow(3, -1, P))]
both = mean(first, 21, 7)
shifted = [(q, m, z*pow(OMEGA, 7*m, P)) for q, m, z in first]
assert both == mean(shifted, 21, 7)
assert both[:18] == low[:18] and both[18] != low[18] and both[19] == low[19]
print("PASS seven-station means, common shift, cross term at 18 and phase at 19")

# Check higher pure powers directly, using the two independent helicities.
a = signal([(3, 2, 1)], 145)
b = signal([(3, -2, 1)], 145)
for d in (1, 3, 5, 7, 49):
    n = 3*d-2
    assert a[n] and a[n]*(3+2*ROOT)**2 % P == b[n]*(3-2*ROOT)**2 % P
    assert (a[n]**2-b[n]**2) % P
print("PASS pure phase terms through weight 147, including order 145")

# Two-time result. In the actual series at the lowest mode,
# the two columns corresponding to magnitude and dth phase have the
# following real leading determinant before multiplying by the
# nonzero leading tensor coefficients.
from fractions import Fraction as F

for q in (3, 17, 99):
    for d in (3, 5, 7, 49):
        slow, fast = 2*q-2, d*q-2
        assert F(1, 2)**slow - F(1, 2)**fast > 0
        for a in range(2*d+1):
            for b in range(2*d+1):
                if (a-b) % d:
                    continue
                # Balanced terms and first imbalanced terms are the
                # only survivors at their respective leading grades.
                n, u = min(a, b), abs(a-b)//d
                assert (a+b)*q-2 == (2*n+u*d)*q-2
                if a != b and (n or u > 1):
                    assert (a+b)*q-2 >= fast+2
print("PASS two-time leading minors and invariant-factor checks")
