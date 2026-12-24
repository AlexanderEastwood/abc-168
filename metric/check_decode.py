"""Exact spectrum checks and certified probabilities for repeated pure labels."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt, prod

if not __debug__:
    raise RuntimeError("Run without optimization.")


def weight(word):
    return bin(word).count("1")


def sign(word):
    return (-1)**weight(word)


def chi(a):
    return (0, 1, 1, -1, 1, -1, -1)[a % 7]


# Z = i C / sqrt(7) acts on eight directions. Its positive and negative
# projectors have common diagonal 1/2. The adjacency matrix acts on constants
# and their orthogonal complement, with projector diagonals 1/8 and 7/8.
directions = range(8)
units = [(1, a) for a in range(7)] + [(0, 1)]
C = [[chi(x*v-y*u) for u, v in units] for x, y in units]
A = [[int(i != j) for j in directions] for i in directions]
for i, j in product(directions, repeat=2):
    assert C[i][j] == -C[j][i] and C[i][j]**2 == A[i][j]
    assert sum(C[i][t]*C[t][j] for t in directions) == -7*int(i == j)
    assert sum(A[i][t]*A[t][j] for t in directions) == 6+int(i == j)
    re, im = 1, 0
    for h in range(1, 7):
        # Compute (i C_ij)^h as a Gaussian integer.
        re, im = -im*C[i][j], re*C[i][j]
        reduced = (-1)**(h//2)*(C[i][j] if h % 2 else A[i][j])
        assert (re, im) == ((0, reduced) if h % 2 else (reduced, 0))


# The principal example has an identity term plus Z tensor Z tensor Z.
# Check its entry support and all nonzero squared overlaps row by row.
labels = list(product(directions, repeat=3))
for x in labels:
    off = 0
    for y in labels:
        c = C[x[0]][y[0]]*C[x[1]][y[1]]*C[x[2]][y[2]]
        assert c*c == int(x[0] != y[0] and x[1] != y[1] and x[2] != y[2])
        off += c*c
    assert off == 343
print("All 512 Gram rows have 343 off-diagonal overlaps of squared modulus 1/343")


def spectrum(columns, rows, h):
    """Tensor sign or adjacency sectors, using integers with one denominator."""
    k = len(columns)
    masks = range(1 << k)
    N = 8**k
    kernel = [c for c in masks if all(sign(c & y) == 1 for y in rows)]
    assert len(kernel)*len(rows) == 1 << k
    assert all(not c or weight(c) >= 3 for c in kernel)
    a = h//2
    scale = 7**a
    denominator = scale**k
    counts = Counter()
    for x in masks:
        # Z has two multiplicities 4. A has eigenvalues 7 and -1 with
        # multiplicities 1 and 7. Their spectral projections are flat.
        local = [(-1 if x >> i & 1 else (1 if h % 2 else 7)) for i in range(k)]
        multiplicity = 4**k if h % 2 else 7**weight(x)
        # The active coordinates of c must be precisely the unequal labels,
        # so the Hadamard power acts separately on each kernel term.
        value = sum((-1)**(a*weight(c))*scale**(k-weight(c))*sign(x & c)
                    * (1 if h % 2 else 7**weight(c & ~x)) for c in kernel)
        # Independently expand the row-space projection at this sector.
        lifted = sum(prod(scale+(-1)**(a+(y >> i & 1))*local[i] for i in range(k))
                     for y in rows)
        assert value*len(rows) == lifted and value >= 0
        counts[value] += multiplicity
    assert sum(counts.values()) == N
    assert sum(t*m for t, m in counts.items()) == N*denominator
    # Direct second trace from per-label squared overlaps, including itself.
    mass = sum(F(1, 7**((h-1)*weight(c))) for c in kernel)
    assert sum(t*t*m for t, m in counts.items()) == N*denominator**2*mass
    if h == 1:
        assert N-counts[0] == 4**k*len(rows)
    elif h == 2:
        assert (0 not in counts) == ((1 << k)-1 in rows)
    else:
        assert 0 not in counts
    return Counter({F(t, denominator): m for t, m in counts.items()})


def three_slots(h):
    if h % 2:
        a = F(1, 343**(h//2))
        return Counter({1-a: 256, 1+a: 256})
    a = F((-1)**(h//2), 343**(h//2))
    return Counter({1+a*(-1)**j*7**(3-j): comb(3, j)*7**j for j in range(4)})


def decimal(q, places=40):
    """Nearest fixed-point decimal for a nonnegative rational, ties upward."""
    factor = 10**places
    rounded = (2*factor*q.numerator + q.denominator)//(2*q.denominator)
    return f"{rounded//factor}.{rounded%factor:0{places}d}"


def certified_success(counts):
    # Rational enclosures of every positive square root give an enclosure
    # of the squared mean. Require both endpoints to round identically.
    lo = hi = 0
    scale = 10**70
    for q, m in counts.items():
        num = q.numerator*scale**2
        root = isqrt(num//q.denominator)
        assert root**2*q.denominator <= num < (root+1)**2*q.denominator
        lo += m*root
        hi += m*(root + int(root**2*q.denominator != num))
    den = scale*sum(counts.values())
    lower, upper = F(lo, den)**2, F(hi, den)**2
    assert 0 <= lower <= upper <= 1
    assert decimal(lower) == decimal(upper)
    return decimal(lower)


cases = 0
for controls in range(1, 4):
    vectors = range(1, 1 << controls)
    for mask in range(1 << len(vectors)):
        selected = [v for v in vectors if mask >> (v-1) & 1]
        space = {sum((weight(y & v) % 2) << i for i, v in enumerate(selected))
                 for y in range(1 << controls)}
        for h in range(1, 7):
            spectrum(selected, space, h)
            cases += 1
assert cases == (2+8+128)*6
print("Exact kernel and row-space spectra, both traces and ranks:", cases, "cases")
print("Three slots, 512 equally likely labels, one unknown label repeated h times")
print("h  rank  Optimal correct guess                       Optimal unambiguous success")
for h in range(1, 7):
    counts = spectrum((1, 2, 3), {0, 3, 5, 6}, h)
    assert counts == three_slots(h)
    assert sum(counts.values()) == 512
    assert sum(lam**2*m for lam, m in counts.items()) == 512*(1+F(1, 343**(h-1)))
    if h % 2:
        assert min(counts) == 1-F(1, 343**(h//2))
    elif h % 4 == 2:
        assert min(counts) == min(three_slots(h-1))
    else:
        assert min(counts) == 1-F(49, 343**(h//2))
    print(f"{h}  {512-counts[0]}   {certified_success(counts)}  {decimal(min(counts))}")
