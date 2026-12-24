"""Independent timing checks for metric/optical.md. Standard library only."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import asin, cos, sin, sqrt
from random import Random


def finite_tables():
    rng = Random(370168)
    tests = 0
    for n in range(5, 10):
        sites = range(n)
        pairs = list(permutations(sites, 2))
        triples = list(permutations(sites, 3))
        rate = [F(1)] + [F(rng.randrange(4, 15), 8) for _ in sites[1:]]
        offset = [F(rng.randrange(-2, 3), 16) for _ in sites]
        time = {(i, j): F(rng.randrange(8, 90), 4) for i, j in pairs}
        for k in sites:
            for i, j in pairs:
                if k not in (i, j):
                    time[i, j] = min(time[i, j], time[i, k] + time[k, j])
        sym = {(i, j): (time[i, j] + time[j, i])/2 for i, j in pairs}
        shifted = {(i, j): time[i, j] + offset[j] - offset[i] for i, j in pairs}
        assert min(shifted.values()) > 0
        reverse = {(i, j): time[j, i] for i, j in pairs}

        def loops(d):
            return {(i, j, k): rate[i]*(d[i, j] + d[j, k] + d[k, i])
                    for i, j, k in triples}

        raw = loops(time)
        assert loops(shifted) == raw and loops(reverse) != raw
        for bits in (0, 3, 6, 9):
            def cost(t):
                return {(i, j, k): bits*(t[i, j, k] + t[i, k, j])/4
                        for i, j, k in triples}

            w = cost(raw)
            assert w == cost(loops(reverse))
            if bits == 0:
                assert not any(w.values())
                continue
            recovered = [F(1)]
            for i in sites[1:]:
                k = 1 if i != 1 else 2
                recovered.append(w[i, 0, k]/w[0, k, i])
            assert rate == recovered
            t = {(i, j, k): val/(bits*recovered[i]) for (i, j, k), val in w.items()}
            for i, j in combinations(sites, 2):
                for rest in combinations([v for v in sites if v not in (i, j)], 3):
                    s = 2*sum(t[i, j, a] for a in rest) + 2*t[rest]
                    s -= sum(t[i, a, b] + t[j, a, b] for a, b in combinations(rest, 2))
                    assert s/3 == sym[i, j]
                    tests += 1

        # Fix the gauge by putting d(0,j) equal to the symmetric length.
        f = [F(0)] + [sym[0, j] - time[0, j] for j in sites[1:]]
        for i, j in pairs:
            canonical = (sym[i, j] if 0 in (i, j) else
                         raw[0, i, j]/rate[0] - sym[0, i] - sym[j, 0])
            assert canonical == time[i, j] + f[j] - f[i]
    print("Exact reconstructions from clock-weighted triple tables:", tests)


def axes():
    def cross(v, w):
        return [v[i-2]*w[i-1] - v[i-1]*w[i-2] for i in range(3)]

    basis = [[int(i == j) for i in range(3)] for j in range(3)]
    all_axes = {}
    for b in product(range(-3, 4), repeat=3):
        def bend(v):
            return sum(z*z for z in cross(b, v))
        k = [[F(bend([x+y for x, y in zip(v, w)]) - bend(v) - bend(w), 2)
              for v in basis] for w in basis]
        size = sum(k[i][i] for i in range(3))/2
        for i, j in product(range(3), repeat=2):
            assert (size if i == j else 0)-k[i][j] == b[i]*b[j]
        key = tuple(map(tuple, k))
        other = all_axes.setdefault(key, b)
        assert b == other or b == tuple(-x for x in other)
    assert len(all_axes) == 172
    print("343 three-dimensional fields, distinct unsigned tensors:", len(all_axes))


def disk():
    def flight(p, q, w):
        r = sqrt(sum((x-y)**2 for x, y in zip(p, q)))
        angle = asin(abs(w)*r/2)
        arc_length = 2*angle/abs(w)
        segment = (angle - sin(angle)*cos(angle))/w**2
        line_integral = w*(p[0]*q[1]-p[1]*q[0])/2
        return arc_length + line_integral - abs(w)*segment

    origin = (0, 0)
    w = 1.5
    for r in (0.1, 0.05, 0.025, 0.0125):
        pts = [origin, (r, 0), (0, r)]
        def loop(omega, step):
            return sum(flight(pts[i], pts[(i+step) % 3], omega) for i in range(3))
        assert abs(loop(w, 1)-loop(-w, -1)) < 1e-13
        assert abs(loop(w, 1)-loop(w, -1)-w*r*r) < 1e-13
        s = (flight(pts[0], pts[1], w)+flight(pts[1], pts[0], w))/2
        estimate = 24*(r-s)/r**3
        assert abs(estimate-w*w) < r*r
    print("Short circular arcs: oriented return difference = twice field times area")
    print("24 (r-S) / r^3 at r = 1/80: %.5f, limit 2.25" % estimate)


def variable_field():
    # Euclidean plane with beta=(x+x^2/2)dy, hence a nonconstant field 1+x.
    # Shoot each directed magnetic path to a fixed endpoint by Newton's method.
    def path(theta, length, sign):
        def derivative(state):
            x, _, a, _ = state
            return (cos(a), sin(a), -sign*(1+x), 1+sign*(x+x*x/2)*sin(a))

        def advance(y, f, step):
            return [a+step*b for a, b in zip(y, f)]
        h = length/48
        y = [0, 0, theta, 0]
        for _ in range(48):
            a = derivative(y)
            b = derivative(advance(y, a, h/2))
            c = derivative(advance(y, b, h/2))
            d = derivative(advance(y, c, h))
            y = advance(y, [u+2*v+2*z+t for u, v, z, t in zip(a, b, c, d)], h/6)
        return y

    def shoot(r, sign):
        theta, length = 0, r
        for _ in range(5):
            x, y, _, val = path(theta, length, sign)
            if abs(x-r)+abs(y) < 1e-14:
                return val
            h = 1e-6
            ax, ay = path(theta+h, length, sign)[:2]
            bx, by = path(theta, length+h, sign)[:2]
            a, b, c, d = (ax-x)/h, (bx-x)/h, (ay-y)/h, (by-y)/h
            theta += ((r-x)*d+y*b)/(a*d-b*c)
            length += (-a*y-c*(r-x))/(a*d-b*c)
        raise AssertionError("Shooting did not converge")

    error = 1.0
    for r in (0.08, 0.04, 0.02, 0.01):
        s = (shoot(r, 1)+shoot(r, -1))/2
        estimate = 24*(r-s)/r**3
        assert abs(estimate-1) < 0.55*error
        error = abs(estimate-1)
    assert error < 0.011
    print("Variable field at r = 1/100: %.4f, limit 1 (numerical)" % estimate)



def tidal_checks():
    # Stationary normal coordinates at a point. There a=I, first derivatives
    # of a vanish, beta=0, N=lapse. Compare metric derivatives with the
    # reconstructed tidal matrix, keeping a general gradient of beta.
    rng = Random(37168)
    spatial = range(1, 4)
    all_indices = range(4)

    def evaluate(lapse, grad, hess, shift):
        sign = [-1, 1, 1, 1]
        n2 = F(lapse**2)

        def dg(i, j, k):
            if k == 0:
                return 0
            if i == j:
                return 2*sign[i]*n2*grad[k]
            return n2*shift[k][i+j] if i*j == 0 else 0

        def gamma(i, j, k):
            return F(dg(i, j, k)+dg(i, k, j)-dg(j, k, i), 2)

        def pair(i, j, k, l):
            return sum(sign[m]*gamma(m, i, j)*gamma(m, k, l)/n2
                       for m in all_indices)

        field = [[shift[i][j]-shift[j][i] for j in all_indices] for i in all_indices]
        values = []
        for i, j in product(spatial, repeat=2):
            ddg00 = -2*n2*(hess[i][j]+2*grad[i]*grad[j])
            direct = (-ddg00/2-pair(i, j, 0, 0)+pair(j, 0, i, 0))/n2**2
            k = sum(field[i][m]*field[j][m] for m in spatial)
            expected = (hess[i][j]-grad[i]*grad[j]+F(k, 4)
                        + (sum(x*x for x in grad) if i == j else 0))/n2
            assert direct == expected
            values.append(direct)
        return values

    zero = [[0]*4 for _ in all_indices]
    for _ in range(64):
        def matrix():
            return [[rng.randrange(-4, 5) for _ in all_indices] for _ in all_indices]
        temp, shift = matrix(), matrix()
        hess = [[temp[i][j]+temp[j][i] for i in all_indices] for j in all_indices]
        grad = [0]+[rng.randrange(-4, 5) for _ in spatial]
        n = F(rng.randrange(1, 8), 3)
        e = evaluate(n, grad, hess, shift)
        flipped = [[-shift[i][j]+hess[i][j] for j in all_indices] for i in all_indices]
        assert evaluate(n, grad, hess, flipped) == e
        assert evaluate(1, [0]*4, hess, zero) == [hess[i][j] for i, j in product(spatial, repeat=2)]
    for w in (1, 2, F(1, 3)):
        hess = [row[:] for row in zero]
        shift = [row[:] for row in zero]
        hess[1][1] = hess[2][2] = -w**2
        shift[1][2], shift[2][1] = w, -w
        assert not any(evaluate(1, [0]*4, hess, shift))
    print("64 exact stationary tidal matrices, gauge changes and prescribed Hessians")
    print("Rotating flat coordinates: tidal cancellation at three angular velocities")


if __name__ == "__main__":
    finite_tables()
    axes()
    disk()
    variable_field()
    tidal_checks()
