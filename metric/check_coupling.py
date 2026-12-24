"""Exhaustive coupling comparison and precision tests on the primitive square."""
from collections import defaultdict
from fractions import Fraction as F
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


LOW, HIGH = F(38, 77), F(79, 153)


def designs(H, n):
    # Each possible earlier pair (q,m) must obey N*delta*m < HIGH*Q/2.
    # Use integer ratios to test the coupling interval before reducing S.
    hi, hd = HIGH.numerator, HIGH.denominator
    lo, ld = LOW.numerator, LOW.denominator
    B = (hi * H) // (2 * hd)
    norms = {x*x + y*y for x in range(isqrt(B)+1) for y in range(isqrt(B)+1)
             if gcd(x, y) == 1 and x*x + y*y <= B}
    divisors = [[] for _ in range(H*B+B+1)]
    for q in range(2, H):
        for k in range(q, len(divisors), q):
            divisors[k].append(q)
    found = []
    for N in sorted(norms):
        for Q in range(n+1, H+1):
            limit = (hi * Q) // (2 * N * hd)
            prior = defaultdict(list)
            for m in range(1, limit+1):
                for delta in range(1, limit//m+1):
                    numerator = N * delta * (2*Q*m + delta)
                    if numerator * hd > hi * (Q*Q - 4):
                        break
                    product = Q*m + delta
                    for q in divisors[product]:
                        if q >= Q:
                            break
                        den = Q*Q - q*q
                        if numerator * ld < lo * den:
                            continue
                        if numerator * hd > hi * den:
                            break
                        M = product // q
                        prior[F(numerator, den), M].append((q, m))
            for (S, M), pairs in prior.items():
                if len(pairs) != n-1:
                    continue
                a = 2*(S+N*M*M)/(Q*Q)
                witness = tuple(sorted(pairs) + [(Q, M)])
                # Recheck the complete earlier spectrum directly by square tests.
                allpairs = []
                for q in range(2, Q+1):
                    z = (a*q*q/2 - S)/N
                    if z.denominator == 1 and z > 0:
                        m = isqrt(z.numerator)
                        if m*m == z:
                            allpairs.append((q, m))
                assert tuple(allpairs) == witness
                found.append((S, a, N, witness))
    return sorted(found)


middle = (F(1, 2), F(1), 1, ((3, 2), (17, 12), (99, 70), (577, 408)))
left = (F(85, 171), F(2, 171), 1, ((16, 1), (79, 6), (92, 7), (497, 38)))
right = (F(57, 112), F(1, 56), 1, ((13, 1), (43, 4), (85, 8), (307, 29)))


def first(row, n):
    return row[:3] + (row[-1][:n],)


expected = {
    2: [(LOW, F(96, 77), 2, ((2, 1), (9, 5))), first(middle, 2),
        (F(20, 39), F(22, 39), 1, ((4, 2), (17, 9))),
        (HIGH, F(182, 153), 1, ((4, 3), (13, 10)))],
    3: [first(row, 3) for row in (left, middle, right)],
    4: [left, middle, right, (F(41, 80), F(1, 40), 1,
                             ((11, 1), (19, 2), (179, 20), (331, 37)))],
}

for n, H in [(2, 17), (3, 99), (4, 577)]:
    rows = designs(H, n)
    assert rows == expected[n]
    for S, a, N, pairs in rows:
        print("n", n, "S", S, "a", a, "N", N, "modes", pairs)


# For two powers t^h, t^b, the negative extreme is at (c*h/b)^(1/(b-h)).
# Raise the equioscillation equation to the integer power b-h.
def distance(h, b):
    lo, hi = F(0), F(1)
    for _ in range(48):
        c = (lo+hi)/2
        if (1-c)**(b-h) > (1-F(h,b))**(b-h)*F(h,b)**h*c**b:
            lo = c
        else:
            hi = c
    return 1-hi, 1-lo


d2, d3 = distance(2, 16), distance(3, 16)
assert d2[0] > d3[1] > 0
assert 12*d2[0] > 9*d3[1]
for h, bounds in [(2, d2), (3, d3)]:
    lo, hi = (int(t*10**8) for t in bounds)
    assert lo == hi
    print("D(", h, ",16) times 10^8 strictly between", lo, "and", lo+1)


# Verify the two-node signed row for an exact rational instance of the duality.
# For t and t² the equioscillating nodes are irrational. Here t and t^3
# have optimal c=3/4, nodes 1/2 and 1, and D=1/4.
assert F(1, 8) - F(3, 4)*F(1, 2) == -F(1, 4) and 1-F(3, 4) == F(1, 4)
w = (-F(8, 3), F(4, 3))
assert sum(abs(a) for a in w) == 4
assert w[0]*F(1, 2)+w[1] == 0 and w[0]*F(1, 8)+w[1] == 1
print("PASS two-node annihilation and sharp coefficient norm")

assert 127**2-112*12**2 == 1
block = list(right[-1])
sequence = []
for _ in range(100):
    for q, m in block:
        assert q*q - 112*m*m == 57
        assert not sequence or sequence[-1] < q
        sequence.append(q)
    nxt = [(127*q+1344*m, 12*q+127*m) for q, m in block]
    assert all(q2 < 254*q for (q2, _), (q, _) in zip(nxt, block))
    block = nxt
assert sequence[2:6] == [85, 307, 2995, 10837]
x, y = 1, 0
for i, q in enumerate(sequence):
    x, y = 3*x+4*y, 2*x+3*y
    assert (q < x) == (i >= 2)
assert 5**4 > 254
print("PASS four seed orbits, first 400 labels and block growth")
