"""Timed triples in a nonlinear chart. Run with Python 3.9+ and assertions on."""
from functools import lru_cache
from itertools import combinations, product
from math import exp, log, pi, sin, sqrt
from random import Random

I = range(3)
ZERO = (0, 0, 0)
AXES = [tuple(int(i == j) for j in I) for i in I]
DIRECTIONS = [v for v in product((0, 1), repeat=3) if sum(v) in (1, 2)]
IDENTITY = [list(row) for row in AXES]


def plus(a, b, s=1):
    return tuple(x+s*y for x, y in zip(a, b))


def scale(a, t):
    return tuple(x*t for x in a)


CENTERS = [ZERO] + [scale(e, s) for e in AXES for s in (-1, 1)]
STATIONS = sorted(set(CENTERS) | {plus(m, v, s) for m in CENTERS
                                  for v in DIRECTIONS for s in (-1, 1)})


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def apply(a, b):
    return tuple(dot(row, b) for row in a)


def bilinear(v, a, w):
    return dot(v, apply(a, w))


def solve(a, rhs):
    """Gauss-Jordan on the positive definite measured matrix."""
    k = [list(row)+[z] for row, z in zip(a, rhs)]
    for i in I:
        assert k[i][i] > 0
        k[i] = scale(k[i], 1/k[i][i])
        for j in I:
            if j != i:
                k[j] = plus(k[j], k[i], -k[j][i])
    return tuple(row[-1] for row in k)


def matrix(q):
    d = [q[e] for e in AXES]
    return [[d[i] if i == j else (q[plus(AXES[i], AXES[j])]-d[i]-d[j])/2
             for i in I] for j in I]


def chart(point):
    x, y, z = point
    return (1.2*x + 0.2*y + 0.5*y*y + 0.2*z*z, 0.9*y + 0.25*z + 0.4*z*z, 1.1*z)


J = [[1.2, 0.2, 0], [0, 0.9, 0.25], [0, 0, 1.1]]
GRAD = (0.15, -0.2, 0.3)
HESS = [[0.7, -0.2, 0.1], [-0.2, -0.8, 0.25], [0.1, 0.25, 0.4]]


def tidal(v, field, lapse):
    w = apply(J, v)
    u = (bilinear(w, HESS, w) - dot(w, GRAD)**2 + dot(GRAD, GRAD)*dot(w, w))
    return lapse*u + field**2*(w[0]**2 + w[1]**2)/4


def mean_time(p, q, field):
    """Uniform field along axis three. Solve the circular helix chord equation."""
    x, y, z = plus(p, q, -1)
    d = sqrt(x*x + y*y + z*z)
    if field == 0 or x*x+y*y == 0:
        return d
    lo, hi = d, 2*d
    assert hi*abs(field) < pi
    for _ in range(55):
        s = (lo + hi)/2
        horizontal_sq = (1-(z/s)**2)*(2*sin(field*s/2)/field)**2
        if horizontal_sq < x*x+y*y:
            lo = s
        else:
            hi = s
    return s-(1-(z/s)**2)*(field*s-sin(field*s))/(2*field)


def instrument(h, noise, field, lapse, oriented=False):
    pts = {v: chart(scale(v, h)) for v in STATIONS}
    if oriented:
        pts[scale(AXES[0], 1/(8*h))] = chart((1/8, 0, 0))
    s = {(a, b): mean_time(pts[a], pts[b], field)
         for a, b in combinations(sorted(pts), 2)}
    rng = Random(16838)

    @lru_cache(None)
    def reading(a, others):
        x = pts[a]
        rate = exp(lapse*(dot(x, GRAD)+bilinear(x, HESS, x)/2))
        length = sum(s[e] for e in combinations(sorted((a,)+others), 2))
        return rate*length/2 + rng.uniform(-noise, noise)

    if not oriented:
        return reading

    @lru_cache(None)
    def trip(a, b, c):
        x = pts[a]
        rate = exp(lapse*(dot(x, GRAD)+bilinear(x, HESS, x)/2))
        total = 0
        for i, j in ((a,b), (b,c), (c,a)):
            p, q = pts[i], pts[j]
            total += s[tuple(sorted((i,j)))] + field*(p[0]*q[1]-p[1]*q[0])/2
        return rate*total + rng.uniform(-noise, noise)

    return trip


def estimated_field_sq(trip, h, metric):
    def loop(l, m):
        assert l in STATIONS and m in STATIONS
        return trip(ZERO, l, m) - trip(ZERO, m, l)

    q = {}
    for i in I:
        a, b, c = AXES[i], AXES[(i+1)%3], AXES[(i+2)%3]
        for v, l, m in [(a, b, c), (plus(a,b), c, plus(a,b,-1))]:
            z = (loop(l,m)+loop(scale(l,-1),scale(m,-1)))/(2*h*h)
            q[v] = z*z
    field_products = matrix(q)
    inv = [solve(metric, axis) for axis in AXES]

    def component(i, k):
        return 3-i-k, 1 if (k-i)%3 == 1 else -1

    def entry(i, j):
        value = 0
        for k, l in product(I, repeat=2):
            if i != k and j != l:
                a, s1 = component(i, k)
                b, s2 = component(j, l)
                value += inv[k][l]*s1*s2*field_products[a][b]
        return value

    return [[entry(i, j) for j in I] for i in I]


def estimate(read, h, trip=None):
    log_rate = {ZERO: 0}
    for v in STATIONS:
        if v == ZERO:
            continue
        a = next(x for x in STATIONS if x not in (v, ZERO))
        if trip is None:
            num = read(v, tuple(sorted((a, ZERO))))
            den = read(ZERO, tuple(sorted((a, v))))
        else:
            anchor = scale(AXES[0], 1/(8*h))
            num = trip(v, anchor, ZERO)
            den = trip(ZERO, v, anchor)
        log_rate[v] = log(num / den)

    def triple(*ijk):
        a, b, c = sorted(ijk)
        return read(a, (b, c))/exp(log_rate[a])

    @lru_cache(None)
    def pair(i, j):
        other = [p for p in STATIONS if p not in (i, j)][:3]
        return (2*sum(triple(i, j, k) for k in other) + 2*triple(*other)
                -sum(triple(i, a, b)+triple(j, a, b)
                     for a, b in combinations(other, 2)))/3

    metrics = {m: matrix({v: (pair(plus(m, v, -1), plus(m, v))/(2*h))**2
                          for v in DIRECTIONS}) for m in CENTERS}
    a = metrics[ZERO]
    da = [[[(metrics[e][i][j]-metrics[scale(e, -1)][i][j])/(2*h)
            for j in I] for i in I] for e in AXES]
    grad = [(log_rate[e]-log_rate[scale(e, -1)])/(2*h) for e in AXES]
    norm_grad = dot(grad, solve(a, grad))
    recovered = estimated_field_sq(trip, h, a) if trip is not None else None
    out, naive = {}, {}
    for v in DIRECTIONS:
        rhs = [sum(v[i]*v[j]*(da[i][j][k]+da[j][i][k]-da[k][i][j])/2
                   for i, j in product(I, repeat=2)) for k in I]
        g = solve(a, rhs)
        vv = bilinear(v, a, v)
        normal = plus(g, v, -dot(rhs, v)/vv)
        w = scale(v, -1)
        defect = pair(w, ZERO)+pair(ZERO, v)-pair(w, v)
        naive[v] = defect/(sqrt(vv)*h**3)
        bend = (naive[v] - bilinear(normal, a, normal)/(4*vv) if trip is None else
                bilinear(v, recovered, v)/4)
        out[v] = (bend
                  + (log_rate[w]+log_rate[v])/h**2 - dot(grad, g)
                  - dot(grad, v)**2 + norm_grad*vv)
    return matrix(out), matrix(naive)


def run_stencils():
    assert len(STATIONS) == 45
    print("Site count:", len(STATIONS))
    for field, lapse in [(0, 0), (0.8, 0), (0, 1), (0.8, 1)]:
        truth = matrix({v: tidal(v, field, lapse) for v in DIRECTIONS})
        errors = []
        for m in (4, 5, 6, 7, 8):
            h = 2.0**(-m)
            read = instrument(h, h**5, field, lapse)
            result, naive = estimate(read, h)
            error = max(abs(truth[i][j]-result[i][j]) for i, j in product(I, repeat=2))
            errors.append(error)
            assert error < 100*h*h
        if field == lapse == 0:
            assert naive[1][1] > 0.25
        print("Field %.1f, lapse %d, worst entry errors:" % (field, lapse),
              " ".join("%.2e" % e for e in errors))
        print("  h from 1/16 to 1/256, absolute noise <= h^5, stored readings:",
              read.cache_info().currsize)


def directed_check():
    for field in (0, 0.8, -0.8):
        truth = matrix({v: tidal(v, field, 1) for v in DIRECTIONS})
        errs = []
        for m in (5, 6, 7, 8):
            h = 2.0**(-m)
            trip = instrument(h, h**4, field, 1, oriented=True)

            def mean(a, others):
                b, c = others
                return (trip(a,b,c)+trip(a,c,b))/4

            result, _ = estimate(mean, h, trip)
            err = max(abs(truth[i][j]-result[i][j]) for i, j in product(I, repeat=2))
            assert err < 400*h*h
            errs.append(err)
        print("Oriented, 46 sites, field %.1f, errors:" % field,
              " ".join("%.2e" % e for e in errs))
    print("  h from 1/32 to 1/256, absolute noise <= h^4, trips:",
          trip.cache_info().currsize)


def gap_check():
    """Numerical illustration of radial Abel inversion and the invisible band."""
    def a(s):
        return exp(16/3 - 1/(s-0.25) - 1/(1-s)) if 0.25 < s < 1 else 0

    def da(s):
        return a(s)*(1/(s-0.25)**2 - 1/(1-s)**2) if 0.25 < s < 1 else 0

    def integral(f):
        return sum(f((i+0.5)/256) for i in range(256))/256

    def psi(s):
        return -2/pi*integral(lambda t: da(s+t*t))

    assert abs(psi(0)) > 0.01
    error = max(abs(a(s)-2*integral(lambda t: psi(s+t*t)))
                for s in (0, 0.05, 0.2, 0.25, 0.5, 0.625, 0.7, 0.88, 1))
    assert error < 1e-9
    print("Abel inversion at nine squared offsets, numerical error < 1e-9")
    print("Central field coefficient psi(0): %.5f" % psi(0))

    rng = Random(380168)
    for q in range(1, 16):
        distances = [2**rng.uniform(-3*q-2, 1) for _ in range(3*q)]
        scales = [2.0**(-j) for j in range(3*q+1)]
        assert any(all(not (h/2 < d < h) for d in distances) for h in scales)
    print("Exceptional interval selection checked for 1 through 15 triples")


if __name__ == "__main__":
    run_stencils()
    directed_check()
    gap_check()
