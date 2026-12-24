"""Check closest labels, tensor derivative counts and short-launch powers."""
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

b, m = 1, 0
for n in range(1, 301):
    b, m = 3*b+4*m, 2*b+3*m
    if n == 1:
        continue
    other = {2: 18, 3: 178}.get(n, 2*b)
    gamma = {2: F(1, 18), 3: F(79, 178)}.get(n, F(1, 2))
    assert other*(1-gamma) == b
    assert other >= 18 and 18*(other-b) >= other
    if n >= 4:
        assert other < 2*9**(n-1)
    for z in (F(1, 2), F(3, 2)):
        # Comparing powers of T when D=T^(-z*gamma).
        assert (other*(1-z*gamma) > b) == (z < 1)
assert F(44, 9)**2 == 24*(1-F(1, 243))
for q, m in ((2, 1), (18, 11), (178, 109)):
    assert 3*q*q == 4*(1+2*m*m)
print("PASS first 300 ranks, exact threshold exponents and sharp witnesses")

# Independent finite search for the first two closest competitors.
# Nm < Q/4 for the lowest frequency and q<Q<=178. Thus m<=44 and N<=44.
best = [10**6, 10**6]
norms = {x*x+y*y for x, y in product(range(7), repeat=2)
         if gcd(x, y)==1 and x*x+y*y<=44}
for N in norms:
    for m in range(1, 45//N+1):
        if 4*N*m >= 178:
            continue
        for q in range(2, 20):
            a = F(1+2*N*m*m, q*q)
            # In the scaled case q need not be below 20. For a rank-two
            # improvement below 18 or rank-three below 178 it would be.
            if N == 1 and a == 1:
                continue
            seen = 0
            for Q in range(q+1,179):
                m2, rem = divmod(a.numerator*Q*Q-a.denominator, 2*N*a.denominator)
                if rem or isqrt(m2)**2 != m2:
                    continue
                best[seen] = min(best[seen], Q)
                seen += 1
                if seen == 2:
                    break
assert best == [18, 178]
print("PASS exact search for next-best labels", best)

# In R_abcd only the wave terms g_ui or g_uu can change.
# List all second derivative slots that survive antisymmetry.
paths = set()
for a, b, c, d in product(range(4), repeat=4):
    if a == b or c == d:
        continue
    for x, y, z, t in ((a,d,b,c), (b,c,a,d), (a,c,b,d), (b,d,a,c)):
        if 0 not in (x,y) or 1 in (x,y,z,t):
            continue
        extra = int(x != y)  # A = J grad(c) versus F containing c²/2
        du = (z,t).count(0)
        angular = 2-du+extra
        assert du <= 1 and 2*angular+du <= 6
        paths.add((du,angular))
assert paths == {(0,2),(0,3),(1,2)}
print("PASS surviving curl derivative orders (null, angular)", sorted(paths))


def determinant(rows):
    rows = [list(map(F, r)) for r in rows]
    d = 1
    for i, r in enumerate(rows):
        assert r[i]
        d *= r[i]
        for v in rows[i+1:]:
            k = v[i]/r[i]
            v[i:] = [a-k*b for a, b in zip(v[i:], r[i:])]
    return d


for labels in [[2,18], [2,18,178], [6,34,198,1154]]:
    n = len(labels)
    assert determinant([[(q-1)*F(i,n)**(q-2) for q in labels]
                        for i in range(1,n+1)]) > 0
print("PASS three exact time matrices at the closest competing geometries")
