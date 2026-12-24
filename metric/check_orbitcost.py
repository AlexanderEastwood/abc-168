"""Exact fixed-depth certificates for positive triangle words, Python 3.9+."""
from fractions import Fraction as Q
from math import ceil

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def atan_bounds(a):
    # Alternating series, even truncation is below the limit.
    t = sum((-1)**i * a**(2*i+1)/(2*i+1) for i in range(160))
    return t, t + a**321/321


p0, p1 = atan_bounds(Q(1, 5))
z0, z1 = atan_bounds(Q(1, 239))
pi0, pi1 = 16*p0 - 4*z1, 16*p1 - 4*z0
assert 3 < pi0 < pi1 < Q(22, 7)
bounds = [(98*a/pi1, 98*b/pi0) for a, b in
          map(atan_bounds, (Q(2, 3), Q(1, 4)))]


def det(a, b, c):
    x, y, z = a
    p, q, r = b
    u, v, w = c
    return x*(q*w-r*v) + y*(r*u-p*w) + z*(p*v-q*u)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def sub(a, b, t):
    return tuple(x - t*y for x, y in zip(a, b))


def returns(scale):
    # Search only. All conclusions use the checked determinant and intervals.
    def vector(row):
        j, r, s = row
        return (j, j*approx[0]-scale*r, j*approx[1]-scale*s)

    def gs():
        ortho, coeff = [], {}
        for i, row in enumerate(rows):
            u = vector(row)
            for k, v in enumerate(ortho):
                coeff[i, k] = t = Q(dot(u, v), dot(v, v))
                u = sub(u, v, t)
            ortho.append(u)
        return coeff, [dot(u, u) for u in ortho]

    approx = [round(scale*a) for a, b in bounds]
    rows = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    i = 1
    while i < 3:
        for k in reversed(range(i)):
            rows[i] = sub(rows[i], rows[k], round(gs()[0][i, k]))
        mu, norm = gs()
        if norm[i] >= (Q(3, 4)-mu[i, i-1]**2)*norm[i-1]:
            i += 1
        else:
            rows[i-1], rows[i] = rows[i], rows[i-1]
            i = max(1, i-1)
    assert abs(det(*rows)) == 1
    return rows


def error(row):
    j, r, s = row
    return [max(abs(j*a-b), abs(j*c-b))
            for (a, c), b in zip(bounds, (r, s))]


def verify_rounding(rows, J, E):
    # A rational surrogate for the target solve. Rounding controls both errors.
    alpha, beta = (a for a, b in bounds)
    vectors = [(j, j*alpha-r, j*beta-s) for j, r, s in rows]
    for i in range(23):
        x, y = Q(i, 23), Q((i*i+5) % 31, 31)
        u = (1+Q(J, 2), x, y)
        n = [round(det(u, vectors[(k+1) % 3], vectors[(k+2) % 3])/det(*vectors))
             for k in range(3)]
        j, r, s = (dot(n, col) for col in zip(*rows))
        assert 1 <= j <= 1+J
        for (lo, hi), p, z in zip(bounds, (r, s), (x, y)):
            assert max(abs(j*a-p-z) for a in (lo, hi)) <= E + (hi-lo)*j


def certificate(k):
    rows = returns(10**k)
    J = sum(abs(row[0]) for row in rows)
    E = max(map(sum, zip(*(error(row) for row in rows))))/2
    d, j = min((max(error(row)), abs(row[0])) for row in rows if row[0])
    q = 2*j
    length = 98*(5*(1+J)+1+q)
    microrad = ceil(2*pi1*(5*E+2*d)*10**6)
    verify_rounding(rows, J, E)
    print(f"10^{k:2d}    {J:14d}    {q:14d}    {length:16d}    {microrad:8d}")


path = ("4321432434 4324132434 4342132434 3432132434 "
        "3432312434 3423212434 3423121434 3421321434 "
        "3421321343 3421323143 3421232143 3412132143 "
        "3142132143 1342132143 1324132143 1324132413").split()
for a, b in zip(path, path[1:]):
    diff = [i for i in range(10) if a[i] != b[i]]
    i, j = diff[0], diff[-1]
    x, y = a[i], a[i+1]
    gap = abs(int(x)-int(y))
    if j == i+1:
        assert gap > 1 and b[i:j+1] == y+x
    else:
        assert j == i+2 and gap == 1 and a[j] == x and b[i:j+1] == y+x+y

print("Givens rewrites verified:", len(path)-1)
print("Scale              J                 q               depth      urad")
for k in (3, 6, 9, 12, 15, 18):
    certificate(k)


def mul(m, n):
    a, b, c, d = m
    e, f, g, h = n
    return tuple(v % 49 for v in
                 (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h))


def perm(word):
    m = (1, 0, 0, 1)
    for letter in word:
        m = mul(m, {"A": (1, 0, 2, 1), "B": (0, 1, 1, 2),
                    "C": (0, 1, -1, 2)}[letter])
    return m


def fixes(word):
    return perm(word) in ((1, 0, 0, 1), (48, 0, 0, 48))


u, v = "A"*48+"B", "A"*48+"C"
assert fixes("A"*49)
assert fixes(("A"*49+u)*4+"A"*98)
assert fixes((v+u)*2)
filler = (u+v+"A")*2
assert len(filler) == 198 and fixes(filler)
for n in range(9456, 9456+49):
    assert any(n >= 198*b and (n-198*b) % 49 == 0 for b in range(49))
print("Finite records: layer, padding and tail identities verified modulo 49.")
print("All 49 excess-length classes verified starting at 9456.")
