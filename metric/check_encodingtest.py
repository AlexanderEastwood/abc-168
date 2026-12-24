"""Exact finite checks for encodingtest.md. Standard library, Python 3.9+."""
from fractions import Fraction as F
from itertools import permutations, product
from collections import Counter

I = range(3)


# Arithmetic in Z[zeta_7]. Store the first six coefficients using the
# relation 1+zeta+...+zeta^6=0 to remove the seventh.
def red(v):
    return tuple(a-v[6] for a in v[:6])


def z(k):
    return red([int(i == k % 7) for i in range(7)])


O = (0,)*6


def scale(c, x):
    return tuple(c*t for t in x)


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def bar(x):
    return red([x[0], 0, *x[:0:-1]])


def mul(x, y):
    v = [0]*7
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                v[(i+j) % 7] += a*b
    return red(v)


def div(x, d):
    assert all(a % d == 0 for a in x)
    return tuple(a//d for a in x)


def mag(x):
    return mul(x, bar(x))


def mat(f):
    return tuple(tuple(f(i, j) for j in I) for i in I)


def times(x, y):
    return mat(lambda i, j: add(*(mul(x[i][k], y[k][j]) for k in I)))


def star(x):
    return mat(lambda i, j: bar(x[j][i]))


def scalar(n):
    return mat(lambda i, j: scale(n, z(0)) if i == j else O)


def shift(v):
    # The odd basis is e1,e2,e3. P cyclically permutes e1,e2,-e3.
    return (scale(-1, v[2]), v[0], scale(-1, v[1]))


def advance(x, g):
    a, b, c, d = x
    u, v = (a, b) if g == 'A' else (c, d)
    return (u, v, (2*u + (c if g == 'A' else -a)) % 7,
            (2*v + (d if g == 'A' else -b)) % 7)


def orbit():
    one = (1, 0, 0, 1)
    word = one
    for letter in 'CCAC':
        word = advance(word, letter)
    assert word == (3, 0, 0, 5)
    # Omit 1/sqrt(7) on each Fourier factor. A=F D^-2 F^-1, C=F D^-2.
    fourier = mat(lambda i, j: add(z((i+1)*(j+1)),
                                    scale(-1, z(-(i+1)*(j+1)))))
    c = mat(lambda i, j: mul(fourier[i][j], z(-8*(j+1)**2)))
    a = times(c, star(fourier))
    gates = [('A', a, 49), ('C', c, 7)]
    for _, g, d in gates:
        assert times(star(g), g) == scalar(d)
    p = mat(lambda i, j: shift(scalar(1)[j])[i])
    assert times(p, times(p, p)) == scalar(1)
    # CCAC agrees with P up to a common nonzero scalar.
    matrix = times(c, times(a, times(c, c)))
    adj = times(star(p), matrix)
    assert adj[0][0] != O
    assert adj == mat(lambda i, j: adj[0][0] if i == j else O)
    # Each conjugated shift is stored multiplied by 7.
    queue = [one]
    values = {one: mat(lambda i, j: scale(7, p[i][j]))}
    cache = {}
    for x in queue:
        u = values[x]
        for name, gate, d in gates:
            y = advance(x, name)
            if (u, name) not in cache:
                t = times(gate, times(u, star(gate)))
                cache[u, name] = mat(lambda i, j: div(t[i][j], d))
            v = cache[u, name]
            if y not in values:
                values[y] = v
                queue.append(y)
            assert values[y] == v
    orbit_counts = Counter(values.values())
    assert len(queue) == 336 and len(orbit_counts) == 56
    assert set(orbit_counts.values()) == {6}
    for u in orbit_counts:
        assert add(*(u[i][i] for i in I)) == O
        assert times(u, star(u)) == scalar(49)
    for i, j, k, l in product(I, repeat=4):
        val = add(*(mul(u[i][j], bar(u[k][l])) for u in orbit_counts))
        factor = 3*(i == k and j == l)-(i == j and k == l)
        assert val == scale(49*7*factor, z(0))
    print('CCAC cyclic. 336 frames, 56 shifts. All 81 matrix-space moments match.')
    for k in [1, 2, 3]:
        val = add(*(mag(add(*(u[i][i] for i in range(k)))) for u in orbit_counts))
        r = (F(3, k)-1)/8
        assert val == scale(56*49*k*k*r, z(0))
    print('Minimum shift pass rates for k = 1, 2, 3: 1/4, 1/16, 0')


def stability():
    count = 0
    for t, s in product((F(i, 72) for i in range(-12, 13)),
                        (F(i, 20) for i in range(21))):
        m = F(1, 3)-2*t
        r = s+(1-s)*9*t*t/4
        for d in (F(i, 20) for i in range(20)):
            # Survival amplitude d=sqrt(1-z) on level 0, with a chance s
            # of accepting unconditionally instead of testing a purification.
            failure = (1-s)*(1-(1-m*(1-d))**2)
            baseline = 1-((d+2)/3)**2
            assert (failure-baseline)**2 <= 16*r*baseline**2
            count += 1
        if not s:
            assert (3*m-1)**2 == 16*r
    print('Loss comparison:', count, 'rational examples and both limiting signs')


def preparations():
    for j in I:
        yield scalar(1)[j], 1
    # Seven non-axis lines, each supplying three columns of D^a F.
    for a, j in product(range(7), I):
        yield tuple(mul(z(4*a*(i+1)**2), add(z((i+1)*(j+1)),
                    scale(-1, z(-(i+1)*(j+1))))) for i in I), 7


def entanglement():
    vals = list(preparations())
    assert len(vals) == 24
    control = []
    target = []
    for v, norm in vals:
        assert add(*(mag(x) for x in v)) == scale(norm, z(0))
        # Scale both quadratic scores by 49.
        a, b, c = v[0], v[1], scale(-1, v[2])
        abcsum = add(a, b, c)
        q = add(mul(a, a), mul(b, b), mul(c, c),
                scale(-1, add(mul(a, b), mul(b, c), mul(c, a))))
        assert mul(abcsum, q) != O  # all three Fourier coordinates nonzero
        control.append(scale(49//norm**2, add(*(mag(mag(x)) for x in v))))
        target.append(scale(49//norm**2, mag(add(
            *(mul(bar(x), y) for x, y in zip(v, shift(v)))))))
    losses = []
    for x, y in product(control, target):
        # Purity for S is sum |u_i|^4 plus the complementary weight
        # times |<v,Pv>|^2. The linear entropy factors.
        losses.append(mul(add(scale(49, z(0)), scale(-1, x)),
                          add(scale(49, z(0)), scale(-1, y))))
    assert losses.count(O) == 72
    assert add(*losses) == scale(49**2*576*3//8, z(0))
    print('Controlled addition: 504 of 576 products entangled, mean entropy 3/8')
    # In the extremal gate w_{ik}=e_k, the rows have amplitudes v_k u_{k+l}.
    # They are proportional exactly if v has only one occupied coordinate or
    # u is geometric in Fourier coordinates, i.e. a cyclic basis ray.
    basis = [sum(x != O for x in v) == 1 for v, norm in vals]
    assert sum(basis) == 3
    assert sum(not (a or b) for a, b in product(basis, repeat=2)) == 441
    assert 576-(3*24+21*3) == 441
    print('24 full Fourier supports. Sharp minimum entangled output count 441.')
    # Exhaust all triples of permutation bases in the block formula.
    means = set()
    for w in product(permutations(I), repeat=3):
        total = 0
        for i, j, k in product(I, repeat=3):
            if i != j:
                total += (w[i][k] == w[j][k]) + (w[i][k] == w[j][(k+j-i) % 3])
        means.add(1-F(72+total, 144))
    assert min(means) == F(3, 8) and max(means) == F(1, 2)
    assert 576*F(3, 8)/F(2, 3) == 324
    print('216 permutation triples: extrema 3/8 and 1/2. Count bound 324.')


if __name__ == '__main__':
    orbit()
    stability()
    entanglement()
