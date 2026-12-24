"""Check invariant weights, collisions, schedules and error powers."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement as comb

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def ladder(n):
    q, m = 1, 0
    for _ in range(n):
        q, m = 3*q+4*m, 2*q+3*m
        yield q, m


def weights(n, L):
    neutral, charged = [], []
    for q, m in ladder(n):
        assert m % L in {0, 2, L-2}
        (charged if m % L else neutral).append(q)
    products = [sum(v) for v in comb(charged, 2)]
    mixed = Counter(sum(v) for v in comb(charged, L))
    assert len(products) == len(set(products))
    assert all(t % 2 == 0 for t in products)
    assert all(t % 2 == 1 for t in mixed)
    assert not (set(neutral) & {q*L for q in charged})
    for i, q in enumerate(charged):
        # No mixed monomial on this tail at the pure leading weight.
        assert min(map(sum, comb(charged[i:], L))) == L*q
        assert all(L*q < (L-1)*q+h for h in charged[i+1:])
    return sorted(set(neutral) | set(products) | set(mixed)), mixed, charged[-1], max(neutral, default=0)


for L in (3, 5, 7):
    for n in range(1, 11):
        w, mixed, a, b = weights(n, L)
        if L == 7:
            assert b < 7*a
        if n in (1, 2, 3, 10):
            print("stations", L, "cutoff", n, "sufficient samples", len(w),
                  "charged exponent", L*a-2, "neutral exponent", b-2 if b else None)
        if n == 1:
            assert len(w) == 2
        if n == 3 and L == 7:
            assert (L*a-2, b-2) == (117, 97)

# Real collisions among degree-seven charged products already at cutoff 5.
w, mixed, _, _ = weights(5, 7)
q = [x for x, _ in ladder(5)]
assert q[4]+6*q[1] == 6*q[3]+q[0] and mixed[q[4]+6*q[1]] >= 2
print("PASS genuine seventh-degree weight collision at", q[4]+6*q[1])

# Check the schedule matrix exactly for a two-mode seven-station experiment
# with fixed fractions 1/2,1/4,... . This is a scaled Vandermonde matrix.
w, _, _, _ = weights(2, 7)
powers = [F(1, 2**(t-2)) for t in w]
assert len(set(powers)) == len(w) == 11 and min(powers) > 0
for i, x in enumerate(powers):
    for j, y in enumerate(powers):
        assert (x-y != 0) == (i != j)
print("PASS 11 distinct nonzero Vandermonde nodes")
