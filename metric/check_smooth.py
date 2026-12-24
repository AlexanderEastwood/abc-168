"""Finite controls and exact polynomial checks for smooth-arm cancellation."""
from importlib.util import module_from_spec, spec_from_file_location
from math import cos, sin
from pathlib import Path

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

spec = spec_from_file_location('wilson', Path(__file__).with_name('check_wilson.py'))
W = module_from_spec(spec)
spec.loader.exec_module(W)


def read(rank, alpha, h):
    theta, speed = .67, 2.2

    def b(a):
        x = alpha + (speed*cos(a) if rank == 2 else 0)
        return (0., x, speed*sin(a), 0.)

    def baseline(u):
        return W.transport(lambda _: b(theta), 0., u, 96)

    def bump(y):
        return max(0., 1-y*y)**5

    def axis(t):
        def excursion(sign):
            def generator(u):
                return b(theta+sign*h*h*bump((u-t)/h))
            V = W.transport(generator, t-h, t+h, 192)
            return W.mul(W.inv(baseline(t+h)), W.mul(V, baseline(t-h)))
        # Independent midpoint integration with a higher sample count.
        n = 1024
        integral = 2*h*sum(sin(h*h*bump(2*(i+.5)/n-1)) for i in range(n))/n
        den = speed*integral*(1 if rank == 2 else cos(theta))
        return W.scale(1/den, W.sub(excursion(1), excursion(-1))[1:])

    v = W.scale(.5/h, W.sub(axis(h), axis(-h)))
    # Perturb the rough axis deliberately.
    a = W.norm(v) * (1 if W.dot(v, W.unit((.14,-.09,1))) >= 0 else -1)
    return -(a+speed)/cos(theta) if rank == 2 else -a


for rank in (2, 3):
    for alpha in (-4., -.7, 0., 1.2, -2.2/cos(.67)):
        coarse = abs(read(rank, alpha, 1/16)-alpha)
        fine = abs(read(rank, alpha, 1/64)-alpha)
        assert fine < .01 and fine < coarse/6+1e-7, (rank, alpha, coarse, fine)
print("PASS signed reconstruction for both ranks, including zero-derivative cases")


def polyadd(p, q, sign=1):
    return [W.add(a, W.scale(sign, b)) for a, b in zip(p, q)]


def product(p, q):
    return [W.add(*(W.mul(p[k], q[t-k]) for k in range(t+1))) for t in range(len(p))]


def cell(index, active, s, limit):
    # Truncated quaternion series in h, start x = index*h.
    # General noncommuting transfers obeying the derivative orders.
    out = [W.one]
    for power in range(1, limit+1):
        val = (index+2)**(power-1)
        out.append((0, val, power*val, -val))
        if active and power >= s+2:
            u = (index+3)**(power-s-2)
            out[-1] = W.add(out[-1], (0, 2*u, -u, 3*u))
    return out


for s in (1, 2, 4):
    for level in range(1, 7):
        n, target = 2**level, s+2+level
        pairs = [(cell(i, True, s, target), cell(i, False, s, target))
                 for i in range(n)]
        direct = [W.one] + [(0,)*4]*target
        for i, pair in enumerate(pairs):
            direct = product(pair[bin(i).count('1') % 2], direct)
        while len(pairs) > 1:
            pairs = [(product(d, a), product(c, b))
                     for (a,b), (c,d) in zip(pairs[::2], pairs[1::2])]
        left, right = pairs[0]
        assert left == direct
        diff = polyadd(left, right, -1)
        assert all(not any(x) for x in diff[:target])
        assert any(diff[target])
print("PASS 18 exact time-dependent quaternion recursions through six levels")
