#!/usr/bin/env python3
"""Finite checks for odd Farey levels. Run python3 -IB -S profiles.py.

Every decision uses integers or fractions. Decimal columns are for display.
The direct calculation applies the determinant adjacency to a point mass.
A separate calculation multiplies local *oriented* counts via CRT. It
identifies the two signs only after all prime powers have been combined.

Let alpha=sum(1/p), B=sum(1/p^2) over distinct prime divisors, and
s=exp(-alpha). For independent Poisson(alpha) variables X and Y, compare
the TV distances at lengths 2,3,4 to 1-s, E[(1-s*(2^X+2^Y)/2)_+], 0.
The last control replaces the two-sign expression by E[(1-s*2^X)_+].
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def factors(n):
    """Return (p,q) for each exact prime power q=p^e dividing n."""
    check(n > 2 and n % 2, "odd level required")
    r, p = [], 3
    while p*p <= n:
        q = 1
        while n % p == 0:
            n //= p
            q *= p
        if q > 1:
            r.append((p, q))
        p += 2
    if n > 1:
        r.append((n, n))
    return r


def valuation(z, p, q):
    """Valuation truncated at e, including when z=0 mod q."""
    z %= q
    j = 0
    while q > 1 and z % p == 0:
        j += 1
        q //= p
        z //= p
    return j


def local(x, d, p, q):
    """Oriented word counts at t=2,3,4 for primitive (x,d) mod q."""
    u = q - q//p
    k = valuation(d, p, q)
    # Two digits give (ab-1,b). At length three c=ad-x and bc=d+1.
    # If p|d, c is a unit. Otherwise count bc=d+1 by valuation of b.
    two = p**k if (x+1) % (p**k) == 0 else 0
    j = valuation(d+1, p, q)
    three = q if k else (j+1)*u + (q//p if (d+1) % q == 0 else 0)
    # The penultimate column (s,v) obeys sd-xv=1. For k=0 sum the
    # three-digit counts over all v. Otherwise v=-1/x mod p^k with
    # p^k choices of s each. If x=1 mod p^k the sum over v counts
    # precisely the pairs (b,c) with p^k dividing bc.
    if not k:
        four = q*q + (q//p)**2
    else:
        j = valuation(x-1, p, q)
        four = q*(q+k*u) if j >= k else q*(j+1)*u
    return two, three, four


def direct(n, parts):
    """All sign classes tested at each step. No CRT input to the walk."""
    vertices = [(a,b) for a in range(n) for b in range(n)
                if gcd(a,b,n) == 1 and (a,b) < (-a % n,-b % n)]
    rows = [[i for i,(x,d) in enumerate(vertices) if (a*d-b*x) % n in (1,n-1)]
            for a,b in vertices]
    check(all(len(row) == n for row in rows), "degree")
    counts = [int(v == (1,0)) for v in vertices]
    size = len(vertices)
    tv = []
    for t in range(1,5):
        counts = [sum(map(counts.__getitem__, row)) for row in rows]
        check(sum(counts) == n**t, "walk mass")
        if t == 1:
            continue
        for (x,d), count in zip(vertices, counts):
            predicted = sum(prod(local(r*x,r*d,p,q)[t-2] for p,q in parts)
                            for r in (1,-1))
            check(count == predicted, ("endpoint", n,t,x,d,count,predicted))
        tv.append(F(sum(abs(size*c - n**t) for c in counts), 2*size*n**t))
    return tuple(tv)


def crt(n, parts):
    """Compress multiplicities of counts, never endpoint probabilities.

    M is the number of oriented primitive pairs. Under uniform sampling
    the signed likelihood ratio is M*(a+b)/(2*n^t). TV is the expected
    positive deficit below 1. The control averages signs prime by prime.
    """
    M = prod(q*q - (q//p)**2 for p,q in parts)
    hist = [Counter({(1,1): 1}) for _ in range(3)]
    wrong = Counter({1: 1})
    for p,q in parts:
        h = [Counter() for _ in range(3)]
        for x,d in product(range(q), repeat=2):
            if x % p or d % p:
                plus, minus = local(x,d,p,q), local(-x,-d,p,q)
                for freq, pair in zip(h, zip(plus,minus)):
                    freq[pair] += 1
        for i, freq in enumerate(h):
            nxt = Counter()
            for (a,b), m in hist[i].items():
                for (c,d), r in freq.items():
                    nxt[a*c,b*d] += m*r
            hist[i] = nxt
        nxt = Counter()
        for a,m in wrong.items():
            for (c,d),r in h[1].items():
                nxt[a*(c+d)] += m*r
        wrong = nxt

    def deficit(items, den):
        size = mass = gap = 0
        for count, mult in items:
            size += mult
            mass += count*mult
            gap += max(0, den-M*count)*mult
        check(size == M and mass == den, "CRT normalization")
        return F(gap, den*M)

    tv = tuple(deficit(((a+b,m) for (a,b),m in freq.items()), 2*n**t)
               for t,freq in enumerate(hist,2))
    return tv, deficit(wrong.items(), 2**len(parts)*n**3)


def profiles(alpha):
    """Enclose D2 and D3 profiles and the single-sign control.

    For exp(alpha), sum through order 48. Ratios after the next term
    are at most alpha/50, giving a geometric upper bound on the rest.
    For s=exp(-alpha), any i with s*2^i >= 2 makes the bivariate
    positive deficit zero for every j. The finite truncation is exact.
    """
    check(0 < alpha <= 4, "range of numerical examples")
    a = total = F(1)
    for i in range(1,49):
        a *= alpha/i
        total += a
    tail = a*alpha/49 / (1-alpha/50)
    lo, hi = 1/(total+tail), 1/total
    weights = []
    a = F(1)
    while lo*2**len(weights) < 2:
        weights.append((2**len(weights),a))
        a *= alpha/len(weights)

    def both(s):
        return sum(u*v*max(0, 1-s*(i+j)/2)
                   for (i,u),(j,v) in product(weights,repeat=2))

    def one(s):
        return sum(u*max(0, 1-s*i) for i,u in weights)

    boxes = ((1-hi,1-lo), (lo**2*both(hi),hi**2*both(lo)), (lo*one(hi),hi*one(lo)))
    check(all(0 <= b-a < F(1,10**25) for a,b in boxes), "profile bounds")
    return boxes


def audit(n, use_graph):
    parts = factors(n)
    alpha = sum(F(1,p) for p,q in parts)
    B = sum(F(1,p*p) for p,q in parts)
    tv, wrong = crt(n, parts)
    if use_graph:
        check(direct(n, parts) == tv, ("TV", n))
    p2,p3,single = profiles(alpha)
    for D,box,r in zip(tv,(p2,p3,(0,0)),(3,7,1)):
        check(max(abs(D-a) for a in box) <= r*B, ("profile",n,r))
    return (alpha,B,tv[0],p2[0],tv[1],p3[0],tv[2]), wrong, single


def display(values):
    return " ".join(f"{float(v):.7f}" for v in values)


def main():
    small = tuple(range(3,50,2)) + (63,75,105)
    large = (225,675,1001,3**5*5**3*7**2,101*103*107*109*113*127*131*137*139)
    results = {n: audit(n,n in small) for n in small+large}
    print("Exact adjacency vs CRT, all endpoints at t=2,3,4 from infinity")
    print("Levels", *small)
    print("TV and profiles rounded for display. Certified profile widths < 1e-25.")
    print(f"{'level':>20}  alpha     B         D2        profile2  D3        profile3  D4")
    for n in (9,15,45,105)+large:
        print(f"{n:>20}  {display(results[n][0])}")
    # At 15 the wrong signs happen to give the same TV, but different
    # probabilities. Show the discrepancy at the vertex of (0,1).
    pairs = [(local(0,1,p,q)[1],local(0,-1,p,q)[1]) for p,q in factors(15)]
    real = F(sum(prod(row) for row in zip(*pairs)),15**3)
    alt = F(prod(a+b for a,b in pairs),2*15**3)
    check(real != alt and results[15][0][4] == results[15][1], "sign control 15")
    print(f"n=15 at t=3, probability of (0,1) mod sign {real}, local signs {alt}, equal TV.")
    vals,wrong,_ = results[45]
    check((vals[4],wrong) == (F(653,5400),F(47,400)), "sign control 45")
    print(f"n=45 at t=3, true TV {vals[4]}, independent local signs {wrong}.")
    vals,_,single = results[large[-1]]
    gap = single[0]-vals[4]
    check(gap > 7*vals[1], "single-sign control should violate the 7B bound")
    print(f"Last level, single-sign profile minus D3 {float(gap):.7f} > 7B {float(7*vals[1]):.7f}.")
    print("alpha   profile2  profile3  single-sign control")
    for alpha in map(F, ("1/2","1","2","4")):
        print(f"{str(alpha):>5}   {display(a for a,b in profiles(alpha))}")
    print(f"PASS for {len(results)} levels with bounds 3B, 7B, B.")


if __name__ == "__main__":
    main()
