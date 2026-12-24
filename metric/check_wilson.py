"""Read a moving Hopf frame from finite loop traces. Standard library only."""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
from math import atan2, ceil, cos, exp, pi, sin, sqrt

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def scale(t, x):
    return tuple(t*a for a in x)


def sub(x, y):
    return add(x, scale(-1, y))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def norm(x):
    return sqrt(dot(x, x))


def unit(x):
    return scale(1/norm(x), x)


def cross(x, y):
    a, b, c = x
    d, e, f = y
    return (b*f-c*e, c*d-a*f, a*e-b*d)


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def inv(x):
    return (x[0], -x[1], -x[2], -x[3])


def power(x, n):
    y = one
    while n:
        if n % 2:
            y = mul(y, x)
        n //= 2
        x = mul(x, x)
    return unit(y)


def log_unit(x):
    r = norm(x[1:])
    return (0, *scale(atan2(r, x[0])/r, x[1:])) if r else (0, 0, 0, 0)


one, i, j, k = basis = tuple(tuple(int(a == b) for a in range(4)) for b in range(4))


def check_spin():
    def verify(a2, a3, terms):
        for n, v in enumerate(basis):
            expected = (0, 0, 0, 0)
            for c, r, s in terms:
                if n == r-1:
                    expected = add(expected, scale(c, basis[s-1]))
                if n == s-1:
                    expected = sub(expected, scale(c, basis[r-1]))
            assert sub(mul(a3, v), mul(v, a2)) == expected
    # Twice each potential. Test three independent coefficients separately.
    for a, b, c in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        verify((0, a, -b-c, 0), (0, -a, b-c, 0),
               [(-2*a, 1, 2), (2*b, 1, 3), (2*c, 2, 4)])
        verify((0, c-b, a, 0), (0, c+b, -a, 0),
               [(-2*a, 1, 3), (2*c, 3, 4), (2*b, 1, 2)])
    print("PASS spin convention on four tangent axes and both solutions")


def transport(generator, start, stop, n):
    """RK4 on U' = generator(t) U/2, followed by norm correction."""
    step = (stop-start)/n
    U = one
    for d in range(n):
        t = start+d*step
        a = generator(t)
        b = generator(t+step/2)
        c = generator(t+step)
        p = mul(a, U)
        q = mul(b, add(U, scale(step/4, p)))
        r = mul(b, add(U, scale(step/4, q)))
        s = mul(c, add(U, scale(step/2, r)))
        U = add(U, scale(step/12, add(p, scale(2, q), scale(2, r), s)))
    return unit(U)


def tomography(A, B, noise):
    """Only real trace data enter the reconstruction."""
    def read(z, index):
        return z[0]+noise*sin(1.5+index)
    a, b, ab = read(A, 0), read(B, 1), read(mul(A, B), 2)
    la = sqrt(1-a*a)
    bx = (a*b-ab)/la
    by = sqrt(1-b*b-bx*bx)
    assert la*by > .01

    def observe(z, tag):
        r = read(z, tag)
        x = (a*r-read(mul(A, z), tag+1))/la
        y = (b*r-read(mul(B, z), tag+2)-bx*x)/by
        c = ab*r-read(mul(mul(A, B), z), tag+3)
        w = (c-a*(bx*x+by*y)-b*la*x)/(la*by)
        return unit((r, x, y, w))
    return observe


def trial(rank, sign):
    theta = (.19, 1.21, -.93)
    w = 1.6
    delta = w*sin(.89)
    beta = (cos(.31)-cos(1.29))*2.8/2
    target = 1.1

    def alpha(t):
        return sign*(.6+sin(.9*t)-.3*cos(1.7*t))

    @lru_cache(None)
    def U(l, t):
        def generator(u):
            if rank == 2:
                return (0, -w*sin(theta[l]), alpha(u)+w*cos(theta[l]), 0)
            return (0, -alpha(u), -delta, 0)
        return transport(generator, 0., t, ceil(t*600))

    S = (cos(beta), -sin(beta), 0, 0)
    labels = (1, 2) if rank == 2 else (0,)

    def curve(l, t):
        a = U(0, t)
        if rank == 2:
            return mul(inv(a), U(l, t))
        return mul(inv(a), mul(S, a))

    if rank == 2:
        A, B = curve(1, .64), curve(2, .64)
    else:
        A, B = S, curve(0, .64)

    def estimate(h, repeated, noise):
        observe = tomography(A, B, noise)
        g, dg = {}, {}
        for l in labels:
            values = []
            for offset in (-1, 0, 1):
                t = target+offset*h
                tag = 4+4*(3*l+offset+1)
                if repeated:
                    p = mul(curve(l, t+h), inv(curve(l, t-h)))
                    m = int(.25/h)
                    z = power(p, m)
                    assert z[0] > 0
                    values.append(scale(1/(2*m*h), log_unit(observe(z, tag))))
                else:
                    values.append(observe(curve(l, t), tag))
            left, middle, right = values
            derivative = scale(.5/h, sub(right, left))
            if repeated:
                g[l], dg[l] = middle, derivative
            else:
                second = scale(1/(h*h), add(left, right, scale(-2, middle)))
                g[l] = mul(derivative, inv(middle))
                dg[l] = sub(mul(second, inv(middle)), mul(g[l], g[l]))
        if rank == 3:
            z = observe(curve(0, target), 38)
            dz = mul(g[0], z)
            ddz = mul(add(dg[0], mul(g[0], g[0])), z)
            return -dot(z[1:], cross(dz[1:], ddz[1:]))/(sin(beta)**3*delta**2)
        a, b = [w*(cos(t)-cos(theta[0])) for t in theta[1:]]
        c, d = [w*(sin(t)-sin(theta[0])) for t in theta[1:]]
        def combine(x, y, data):
            return scale(2/(a*d-b*c), add(scale(x, data[1][1:]), scale(y, data[2][1:])))
        oi, oj = combine(d, -c, g), combine(-b, a, g)
        dot_j = combine(-b, a, dg)
        return -dot(dot_j, cross(oi, oj))-w*cos(theta[0])

    for repeated in (False, True):
        h = 1/512
        exact = estimate(h, repeated, 0)
        assert abs(exact-alpha(target)) < 2e-4
        # Perturb each scalar trace with a deterministic error bounded by eps.
        eps = h**(2 if repeated else 3)
        noisy = estimate(h, repeated, eps)
        assert abs(noisy-alpha(target)) < 20*h
        print('Rank %d, %-8s target % .5f recovered % .5f noisy % .5f' %
              (rank, 'repeated' if repeated else 'ordinary', alpha(target), exact, noisy))


def hidden_bump():
    # Rank two, w=1. A smooth compact primitive h^2 f(u/h).
    # Compare the rectangle from -h to h at 0 and pi/2 against zero motion.
    def generator(angle, amplitude, h):
        def rhs(t):
            r = t/h
            a = 0.
            if abs(r) < 1:
                a = amplitude*h*exp(1-1/(1-r*r))*(1-2*r*(1+r)/(1-r*r)**2)
            return (0, -sin(angle), a+cos(angle), 0)
        return rhs

    def rectangle(h, a):
        u, v = [transport(generator(theta, a, h), -h, h, 256) for theta in (0., pi/2)]
        return mul(inv(u), v)

    for repeated in (False, True):
        errors = []
        for h in (1/32, 1/64, 1/128):
            n = int(.25/h) if repeated else 1
            errors.append(norm(sub(power(rectangle(h, 1.), n), power(rectangle(h, 0.), n))))
        factor = 4 if repeated else 8
        assert all(abs(a/b-factor)<.03 for a,b in zip(errors, errors[1:]))
        print('Bump test, %s transport differences shrink by about %d per halving' %
              ('repeated' if repeated else 'ordinary', factor))


def bounded_trial(rank, radius=.5):
    """Directly integrate smooth angular detours, including the dphi term."""
    theta, w, c = .53, 2.8, 1.6
    delta = w*sin(theta)
    target = 1.18
    N = 160

    def profile(s):
        if abs(s) >= 1:
            return 0., 0.
        r = 1-s*s
        f = exp(1-1/r)
        return f, -2*s*f/(r*r)

    def gen(alpha, a, da):
        if rank == 2:
            return (0, alpha+w*cos(theta+a), w*sin(theta+a), 0)
        return (0, alpha-da, delta, 0)

    def alpha(t):
        return .8+.3*sin(1.2*t)

    @lru_cache(None)
    def baseline(t):
        if not t:
            return one
        return transport(lambda u: gen(alpha(u), 0, 0), 0, t, ceil(480*t))

    def detour(t, h, sign, radius=radius):
        def rhs(u):
            f, df = profile((u-t)/h)
            return gen(alpha(u), sign*c*h**radius*f, sign*c*df*h**(radius-1))
        V = transport(rhs, t-h, t+h, N)
        return mul(inv(baseline(t+h)), mul(V, baseline(t-h)))

    # Chronologically B then A then Z. Only the real parts of the specified
    # products enter tomography, with Re(ZAB) = Re(ABZ).
    # Fixed-size references can use the same calibrated amplitudes for every p.
    B = detour(.2, .2, 1, .5)
    A = detour(.6, .2, -1, .5)

    def estimate(h, noise, return_axes=False):
        sh = lh = cost = 0.
        for r in range(N+1):
            f, df = profile(2*r/N-1)
            a = c*h**radius*f
            weight = (1 if r in (0, N) else (4 if r % 2 else 2))*2/(3*N)
            sh += weight*sin(a)
            lh += weight*(cos(a)-1)
            speed_factor = abs(c*df)/(cos(theta) if rank == 3 else 1.)
            if radius == 1:
                cost = max(cost, speed_factor)
            else:
                cost += weight*speed_factor**(1/(1-radius))
        assert 0 < cost < 30
        speed = w if rank == 2 else delta
        sh *= h*speed/2
        lh *= h*speed/2
        observe = tomography(A, B, noise)
        axes = []
        for u in (-1, 0, 1):
            t = target+u*h
            pos = observe(detour(t, h, 1), 5+9*(u+1))
            neg = observe(detour(t, h, -1), 9+9*(u+1))
            Paxis = scale(.5/sh, sub(pos, neg)[1:])
            Laxis = scale(.5/lh, add(pos, neg)[1:])
            axes.append((Paxis, Laxis))
        dP = scale(.5/h, sub(axes[2][0], axes[0][0]))
        Paxis, Laxis = axes[1]
        if return_axes:
            return (*Paxis, *Laxis, *dP)
        return signed(Paxis, Laxis, dP)

    def signed(Paxis, Laxis, dP):
        if rank == 2:
            return (-dot(dP, cross(Laxis, Paxis))-w)/cos(theta)
        return dot(dP, Laxis)

    if radius != .5:
        # Smooth example, test all powers below regularity s=2.1.
        exponents = [1, 2] if radius in (0., 1.) else [2/3, 1, 4/3, 5/3, 2]
        weights = [1.]
        for exponent in exponents:
            root = 2**(-exponent)
            weights = [(a-root*b)/(1-root)
                       for a,b in zip([0.]+weights, weights+[0.])]
        assert abs(sum(weights)-1) < 1e-9
        for exponent in exponents:
            assert abs(sum(x*2**(-exponent*j) for j,x in enumerate(weights)))<1e-9
        h = 1/16
        values = [estimate(h/2**n,0., True) for n in range(len(weights))]
        ans = add(*(scale(w,z) for w,z in zip(weights,values)))
        improved = signed(ans[:3],ans[3:6],ans[6:])
        assert abs(improved-alpha(target)) < .01*abs(estimate(h,0.)-alpha(target))
        return
    for h in (1/32, 1/64, 1/128):
        clear = estimate(h, 0.)
        noisy = estimate(h, h**3.5)
        assert abs(clear-alpha(target)) < 40*h*h
        assert abs(noisy-alpha(target)) < 20*h
    print('Rank %d bounded travel: signed reconstruction and noisy stencils verified' % rank)


def endpoint_test(rank):
    """Both arms end inside the support of the hidden pulse."""
    theta, w, c = .53, 2.8, 1.6
    delta = w*sin(theta)

    def generator(alpha, a, da):
        if rank == 2:
            return (0, alpha+w*cos(theta+a), w*sin(theta+a), 0)
        return (0, alpha-da, delta, 0)

    ref = transport(lambda u: generator(0, sin(pi*u)**2, pi*sin(2*pi*u)), 0, 1, 400)
    direct = transport(lambda u: generator(0, 0, 0), 0, 1, 400)

    def trace(h, perturbed):
        def pulse(u, active):
            r = u/h
            a = c*sqrt(h)*sin(pi*r)**2 if active else 0.
            da = c*pi*sin(2*pi*r)/sqrt(h) if active else 0.
            alpha = 0.
            if perturbed and abs(r) < 1:
                # Derivative of h^2 r exp(1 - 1/(1-r^2)), with r=u/h.
                alpha = h*exp(1-1/(1-r*r))*(1-2*r*r/(1-r*r)**2)
            return generator(alpha, a, da)
        U = mul(transport(lambda u: pulse(u, True), -h, 0, 200), ref)
        V = mul(transport(lambda u: pulse(u, False), -h, 0, 200), direct)
        return mul(inv(V), U)[0]

    gaps = [abs(trace(h, True)-trace(h, False)) for h in (1/64, 1/128, 1/256, 1/512)]
    ratios = [gaps[i]/gaps[i+1] for i in range(3)]
    assert all(abs(value-2**3.5) < .8 for value in ratios)
    assert abs(ratios[-1]-2**3.5) < abs(ratios[0]-2**3.5)
    print('Rank %d shared endpoint inside pulse: halving ratios approach 2^(7/2)' % rank)


def shots():
    axes = [scale(sign,x) for sign in (1,-1) for x in basis]
    choices = axes+[(Q(3,5),Q(4,5),0,0), (Q(1,2),)*4]
    for u,v in product(choices, repeat=2):
        p = Q(1+dot(u,v),2)
        assert p==Q(dot(add(u,v),add(u,v)),4)
        t = 2*p-1
        # Orthogonal records. Entries indexed by the two readout signs.
        law = {(x,y): Q(dot(add(u,scale(x*y,v)),add(u,scale(x*y,v))),8)
               for x,y in product((1,-1),repeat=2)}
        assert law[1,1]+law[1,-1] == Q(1,2)
        assert law[1,1]+law[-1,-1] == p
        for nu in (Q(0), Q(3,5), Q(1)):
            re, im = t*nu*Q(3,5), t*nu*Q(4,5)
            assert re**2+im**2 == nu**2*t**2
        for a,b in product(choices, repeat=2):
            q = Q(1+dot(a,b),2)
            # Affinity >= Re inner product of two final purifications.
            z = Q(dot(u,a)+dot(v,b),2)
            s,t = p*q,(1-p)*(1-q)
            assert z<=0 or s+t>=z*z or 4*s*t>=(z*z-s-t)**2
    print('PASS two-path probabilities and affinity bound, 10000 arm quadruples')


if __name__ == '__main__':
    check_spin()
    for rank in (2, 3):
        for sign in (-1, 1):
            trial(rank, sign)
    hidden_bump()
    for degree in (2, 3):
        bounded_trial(degree)
        endpoint_test(degree)
        for rad in (0., 1/3, 1.):
            bounded_trial(degree, rad)
        print('Rank %d multiscale weights and reconstruction verified for p=1, 3/2, infinity' % degree)
    shots()
    print("PASS")
