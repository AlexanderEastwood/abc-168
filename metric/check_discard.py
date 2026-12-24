"""Representative checks of the retained-path experiment and its converse."""

from cmath import phase, exp
from math import pi, cos, sin, sqrt, hypot, comb, fsum
from random import Random

rng = Random(1924)


def linear(x, u, y, v):
    return tuple(x*a+y*b for a, b in zip(u, v))


def spin(h):
    """Return exp(-i h.sigma) as a flattened two-by-two matrix."""
    d = hypot(*h)
    x, y, z = h
    c, s = cos(d), sin(d)/d if d else 1
    return (c-1j*s*z, s*(-1j*x-y), s*(-1j*x+y), c+1j*s*z)


def distance(A, B):
    # Differences of these real quaternion matrices have equal singular values.
    a, b, c, d = linear(1, A, -1, B)
    assert abs(d-a.conjugate()) < 2e-12 and abs(c+b.conjugate()) < 2e-12
    return hypot(abs(a), abs(b))


n_dilation = 0
for rho in (0, .01, .3, .5, .9, .999, 1-2**-30):
    u = sqrt(1-rho*rho)
    for scale in (1e-5, .3, 2):
        for _ in range(100):
            a, b = [tuple(scale*rng.uniform(-1, 1) for _ in range(3)) for _ in (0, 1)]
            C, D = linear(.5, a, .5, b), linear(.5, a, -.5, b)
            # In the marker basis where (P0-P1)/u=diag(1,-1),
            # marker probabilities are ((1+u)/2,(1-u)/2) and the reverse.
            X, Y = spin(linear(1, C, 1/u, D)), spin(linear(1, C, -1/u, D))
            for sign, H in ((1, a), (-1, b)):
                T = linear((1+sign*u)/2, X, (1-sign*u)/2, Y)
                bound = .5*(rho*hypot(*D)/u)**2
                assert distance(T, spin(H)) <= bound + 5e-13
                n_dilation += 1
print("PASS", n_dilation, "marker and noncommuting spin compression bounds")


def wrap(x):
    return phase(exp(1j*x))


def lift(previous, measured, k):
    return previous + wrap(measured-k*previous)/k


n_phase = 0
for theta in (-pi, -pi+1e-8, -.8, -.01, 0, .33, 2, pi-1e-8, pi):
    for fail in range(13):
        for _ in range(32):
            angle = 0
            for j in range(12):
                k = 2**j
                error = rng.uniform(-1, 1)*(pi/6 if j < fail else pi)
                angle = lift(angle, wrap(k*theta+error), k)
                if j < fail:
                    assert abs(wrap(angle-theta)) <= pi/(6*k)+1e-13
                else:
                    assert abs(wrap(angle-theta)) <= 3*pi/(2**fail)+1e-13
                n_phase += 1
print("PASS", n_phase, "dyadic phase lifts, branch cuts and fallback bounds")

n_axes = 0
for rho in (.25, .7, 1):
    for length in (0, 1e-6, .1, .5, 1):
        for _ in range(80):
            v = tuple(rng.uniform(-1, 1) for _ in range(3))
            v = tuple(a*length/hypot(*v) for a in v)
            t = sqrt(max(0, 1-length**2))*rng.choice((-1, 1))
            w = tuple(rho*a+.01*rng.uniform(-1, 1) for a in v)
            n = tuple(a/hypot(*w) for a in w) if hypot(*w) else (1, 0, 0)
            z = t+1j*sum(a*b for a, b in zip(v, n))
            delta = 1-abs(z)
            assert delta <= (hypot(*linear(1, w, -rho, v))/rho)**2+1e-13
            assert abs(cos(phase(z))-t) <= delta+1e-13
            n_axes += 1
print("PASS", n_axes, "spin direction, visibility and trace bias checks")

pilots = 0
for M in (4, 8, 16, 32, 63, 128, 256):
    for rho in (0, 1/M, 1/sqrt(M), .25, .5, .75, .99, 1-1/M, 1):
        p = (1-rho)/2
        d2 = (1+M*p)/(M*(1+M*rho*rho))
        for b in (.125, 2/7, .5, .875):
            terms = []
            for F in range(M+1):
                pr = comb(M, F)*p**F*(1-p)**(M-F)
                r = 1-2*F/M
                D2 = (1+F)/(M*(1+M*max(r, 0)**2))
                if r < .5:
                    divisor = max(1/sqrt(M), r)
                    V = (1/M+(rho-divisor)**2)/(divisor**2)
                else:
                    J = max(1, M//(16*(1+F))).bit_length()-1
                    K = 2**J
                    assert sum((J-j+1)*2**j for j in range(J+1)) <= 4*K
                    V = 1/(M*K)+1/(M*M)
                    if K*(1-rho) > .75:
                        assert rho < .25 or M*p > 6*(1+F)
                        V += (1-rho)**2
                    if rho < .25:
                        V = 1
                terms.append(pr*min(1, D2**b+V*D2**(b-1)))
            assert fsum(terms) < 256*d2**b
            pilots += 1
print("PASS", pilots, "pilot allocation and conditional risk sums")
