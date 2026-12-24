"""Exact degree-budget checks for the first two nonuniform powers."""
from fractions import Fraction as F
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def norms(bound):
    return {x*x+y*y for x in range(isqrt(bound)+1) for y in range(isqrt(bound)+1)
            if gcd(x, y) == 1 and x*x+y*y <= bound}


def check_early(d):
    # Independent search for the first tie at each fixed d < 8.
    values = norms(d*d*17//4)
    for Q in range(3, 18):
        candidates = set()
        for q in range(2, Q):
            for J in values:
                for m in range(1, d*d*Q//(4*J)+1):
                    num = d*d*(Q*Q-q*q)+2*J*Q*Q*m*m
                    den = 2*J*q*q
                    M = isqrt(num//den)
                    if den*M*M == num:
                        assert q*M-Q*m > 0
                        candidates.add((d, J, q, Q, m, M))
        if candidates:
            return Q, candidates
    raise AssertionError("missing small denominator")


def divisors(k):
    for a in range(1, isqrt(k)+1):
        if k % a == 0:
            yield a
            if k//a != a:
                yield k//a


def earliest_pairs(d, primitive):
    # Enumerate every factorization 2*J*u*v = 5*d*d, without restricting
    # either the direction or u to one of the optimality cases.
    if d % 2:
        return
    K = 5*d*d//2
    for J in divisors(K):
        if J not in primitive:
            continue
        for u in divisors(K//J):
            v = K//(J*u)
            if u >= v or (u+v) % 4 or (v-u) % 6:
                continue
            assert u % 2 == v % 2 == 0
            if J*u*u < 64:
                assert (J, u) in ((1, 4), (10, 2))
            m, M = (v-u)//6, (u+v)//4
            yield d, J, 2, 3, m, M


def predicted(D):
    if D == 1:
        return 1, 1, 3, 17, 2, 12
    if D <= 3:
        return 2, 1, 2, 6, 1, 5
    if D <= 7:
        return 4, 2, 2, 4, 1, 4
    if 28 <= D <= 31:
        return 28, 10, 2, 3, 16, 25
    t = D//8
    if t % 3 == 0:
        t -= 1
    return 8*t, 1, 2, 3, (20*t*t-2)//3, 1+10*t*t


def verify_spectrum(row):
    d, J, q, Q, m, M = row
    a = F(d*d + 2*J*m*m, d*d*q*q)
    assert a*Q*Q == 1 + F(2*J*M*M, d*d)
    ratio = a*d*d/(2*J)
    assert isqrt(ratio.numerator)**2 != ratio.numerator or (
        isqrt(ratio.denominator)**2 != ratio.denominator)


def k2(row):
    d, J, _, _, _, M = row
    return F(2*J*M*M, d*d)


small = []
for d in range(1, 8):
    Q, candidates = check_early(d)
    assert Q == (17, 6, 13, 4, 5, 6, 6)[d-1]
    small.extend(candidates)
    minimum = min(c[3] for c in small)
    best = [c for c in small if c[3] == minimum]
    assert best == [predicted(d)]
    verify_spectrum(best[0])
    print("denominator", d, "least Q", Q, "budget winner", best[0])

limit = 256
primitive = norms(5*limit*limit//2)
best = set()
frequency_squared = 0
hits = 0
for D in range(1, limit+1):
    for row in earliest_pairs(D, primitive):
        assert D >= 8
        hits += 1
        if k2(row) > frequency_squared:
            best.clear()
            frequency_squared = k2(row)
        if k2(row) == frequency_squared:
            best.add(row)
    if D >= 8:
        assert best == {predicted(D)}
        verify_spectrum(predicted(D))
        if D in (8, 16, 20, 27, 28, 31, 32):
            print("budget", D, "winner", predicted(D), "last k^2", frequency_squared)

for t in range(1, 10001):
    if t % 3 == 0:
        continue
    val = 100*t**4+52*t*t+1
    assert (10*t*t+2)**2 < val < (10*t*t+3)**2
    d = 8*t
    nxt = d+8 if (t+1) % 3 else d+16
    assert nxt <= 2*d
    if d >= 32:
        assert 2*nxt <= 3*d
assert 4*20**2 < 10*16**2 < 4*28**2
print("PASS", hits, "possible earliest pairs through degree", limit)
print("PASS exact winners at every tested budget and nonsquare growth checks")
