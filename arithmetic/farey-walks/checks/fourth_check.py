"""Exact fourth-step referee check. Run python3 -B fourth_check.py.

Count all words by left multiplication on (x,y), independently of path counts.
Reversing an entire four-digit word preserves the uniform law. CRT combines
oriented counts before a single global average. All comparisons are rational.

Write b_p=(1-p^-2)(1-p^-1). On p|y, x=±1 mod p, one local sign
has density b_p, the other at least c_p b_p. Here c_p=2 for genuine
prime powers and 2+1/(p-1) for primes. Indeed the relative factor is the
number of solutions of uv=x-1 mod gcd(y,q) divided by phi(gcd(y,q)).
For a nonzero target of valuation k this ratio is k+1. For zero mod p^s
it is s+1+1/(p-1). The minimum uses y=0 and x=1+p mod q.

Thus the minimum density off the lower-bound event is prod(b_p)(1+c)/2.
Take c=min(c_p) unless 3 divides n, when c=c_3. At p>=5 choose y=0,
x=2 at all other factors. At 3 the only nonexceptional alternative has
density (5/3)b_3. Taking this alternative plus another exceptional factor
costs at least (5/3)(3/2)>7/4, so the minimum uses 3 alone. The lower
bound is exact iff this minimum is at least one. This tests odd n>=3.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, prod


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def factors(n):
    for p in range(3, n + 1, 2):
        if n % p == 0:
            q = 1
            while n % p == 0:
                n //= p
                q *= p
            yield p, q
        if n == 1:
            return


def words(n):
    # For fixed x, a*x-y attains each value in -y mod gcd(x,n)
    # with multiplicity gcd(x,n) as a ranges over all digits.
    current = [[0] * n for _ in range(n)]
    current[1][0] = 1
    for _ in range(4):
        nxt = [[0] * n for _ in range(n)]
        for x, row in enumerate(current):
            g = gcd(x, n)
            bins = [0] * g
            for y, mass in enumerate(row):
                bins[-y % g] += g * mass
            for z in range(n):
                nxt[z][x] = bins[z % g]
        current = nxt
    require(sum(map(sum, current)) == n**4, (n, 'mass'))
    return current


@lru_cache(None)
def local(p, q):
    w = words(q)
    out = Counter()
    # Check every density against an independent count of product residues.
    pairs = {}
    m = 1
    while m < q:
        m *= p
        pairs[m] = Counter(a*b % m for a in range(m) for b in range(m))
    size = q*q - (q//p)**2
    for x, y in product(range(q), repeat=2):
        if x % p == y % p == 0:
            require(w[x][y] == 0, (q, x, y))
            continue
        g = gcd(y, q)
        pred = (F(p**4-1, p**4) if g == 1 else
                F(p*p-1, p*p) * F(pairs[g][(x-1) % g], g))
        require(F(size*w[x][y], q**4) == pred, (q, x, y, 'density'))
        bad = y % p == 0 and x % p in (1, p-1)
        out[w[x][y], w[-x][-y], bad] += 1
    pos = sum(c*max(0,q**4-size*i) for (i,j,bad),c in out.items())
    b = F((p*p-1)*(p-1),p**3)
    require(F(pos,size*q**4) == F(1,p*p)-(1-b)/(p*p-1), (q, 'oriented'))
    return list(out.items())


def check(n, direct=False):
    require(n >= 3 and n % 2, (n, "odd n >= 3 required"))
    fs = list(factors(n))
    size = prod(q*q - (q//p)**2 for p, q in fs)
    den = 2*n**4
    deficit = stat = actual = total = 0
    minimum = den*size
    for row in product(*(local(p, q) for p, q in fs)):
        mass = prod(c for _, c in row)
        hits = prod(v[0] for v, _ in row) + prod(v[1] for v, _ in row)
        total += mass * hits
        deficit += mass * max(0, den-size*hits)
        if any(v[2] for v, _ in row):
            minimum = min(minimum, size*hits)
        else:
            stat += mass
            actual += mass * hits
    tv = F(deficit, size*den)
    require(total == den, (n, 'CRT mass'))
    if direct:
        w = words(n)
        raw = sum(abs(size*(w[x][y]+w[-x][-y])-den)
                  for x, y in product(range(n), repeat=2) if gcd(x,y,n)==1)
        require(F(raw, 2*size*den) == tv, (n, 'full modulus'))
    u = prod(1-F(2,p*p-1) for p,q in fs)
    v = prod(1-F(3,p*p)+F(2,p**3) for p,q in fs)
    require((F(stat,size), F(actual,den)) == (u,v), (n, 'event'))
    lo = u-v
    b = {p:F((p*p-1)*(p-1),p**3) for p,q in fs}
    c = {p:2+F(q==p,p-1) for p,q in fs}
    ratio = c[3] if 3 in c else min(c.values())
    m = prod(b.values()) * F(1+ratio,2)
    require(m == F(minimum,den) and (tv == lo) == (m >= 1), (n, 'sharpness'))
    # The overlap of product measures dominates the product of overlaps.
    # The oriented exceptional class x=+1 mod p, p|y has no deficit.
    oriented = {p:F(1,p*p)-(1-b[p])/(p*p-1) for p,q in fs}
    hi = 1-prod(1-d for d in oriented.values())
    beta = sum(F(1,p*p) for p,q in fs)
    require(lo <= tv <= hi <= 1-prod(1-F(1,p*p) for p,q in fs) <= beta,
            (n, 'bounds'))
    # The omitted deficit is supported on a stationary mass 1-u.
    require(tv-lo <= (1-u)*max(0,1-m), (n, 'exceptional deficit'))
    return (lo, tv, hi, m)


if __name__ == '__main__':
    results = {n:check(n, True) for n in range(3,202,2)}
    # Direct enumeration without transfer or CRT for the smallest moduli.
    for n in range(3,18,2):
        freq = Counter(((a*(b*(c*d-1)-d)-(c*d-1)) % n, (b*(c*d-1)-d) % n)
                       for a,b,c,d in product(range(n),repeat=4))
        w = words(n)
        require(all(freq[x,y] == w[x][y] for x,y in product(range(n),repeat=2)),
                (n, 'digit tuples'))
    extra = [3**5, 5**4, 7**3, 11**2*3, 5*7**2, 5**2*11, 5*7*11,
             9*25*49, 5*7*11*13*17, 11*13*17*19*23*29*31]
    for n in extra:
        results[n] = check(n)
    print("PASS   Full-modulus digit recurrence vs CRT for 100 odd n from 3 to 201")
    print("PASS   Direct four-digit enumeration for odd n from 3 to 17")
    print("PASS   Local densities, two event masses, lower and upper bounds,")
    print("       minimum exceptional density and exactness criterion for",len(results),"levels")
    print("First strict gap",min(n for n,r in results.items() if r[0]<r[1]))
    print("First strict gap coprime to 3",min(n for n,r in results.items() if n%3 and r[0]<r[1]))
    print("n | event lower bound | exact TV | oriented overlap upper bound | minimum outside event")
    for n in [3,5,9,15,25,27,35,45,69,87,105,175]+extra:
        print(n, *results[n], sep=' | ')
