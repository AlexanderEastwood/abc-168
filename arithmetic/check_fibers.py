"""Finite audits of the digit construction. No real-valued arithmetic."""
from fractions import Fraction
from itertools import product
from math import isqrt


def stage(p, n, old, y):
    # All examples have depth divisible by three and integral target Y.
    assert n%3 == 0
    delta = n//3-old
    b = n//3-isqrt(delta)
    d = p**old
    m = p**b
    L = p**(n//3)
    assert b>old and m%2
    h = isqrt((p**n-1)//2)
    intervals = []
    for t, shift in zip(y,(2,0,2)):
        c = t*L+shift*m
        lo, hi = c-m//2, c+m//2
        assert max(abs(lo),abs(hi))<=h and hi-lo+1==m
        intervals.append((lo,hi))
    # Check all corners. Positive definiteness extends by convexity.
    for a,t,c in product(*intervals):
        assert min(a,c)>0 and a*c>t*t
    for lo,hi in intervals:
        # All earlier classes have exactly the predicted number of lifts.
        for r in range(d):
            start = lo+(r-lo)%d
            assert start <= hi and (hi-start)//d+1==m//d
            assert start+(m//d)*d>hi
        # Every free residue has exactly one lift.
        assert len({x%m for x in range(lo,hi+1)})==m
    return (m//d)**3


def dimension(n):
    free = ideal = old = 0
    for k in n:
        diff = k-3*old
        assert diff > 0
        ideal += diff
        free += 3*max(0,k//3-old-isqrt(diff//3))
        old = k
    return Fraction(ideal,k), Fraction(free,k)


if __name__=='__main__':
    for p,n,old in ((3,24,6),(7,12,2),(11,12,2)):
        sizes={stage(p,n,old,y) for y in ((0,0,0),(1,-2,4),(3,1,2))}
        assert sizes=={p**3}
        print("p",p,"old",old,"new",n,"extensions per prefix",p**3,
              "at zero, null, timelike targets")
    for r in (4,5,7):
        depths=[3*r**i for i in range(18)]
        target=Fraction(r-3,r-1)
        ideal, actual=dimension(depths)
        assert ideal==target+Fraction(6,(r-1)*depths[-1])
        assert 0<ideal-actual<Fraction(1,1000)
        print("ratio",r,"limiting dimension",target)
    depths=[3]
    for i in range(2,41):
        depths.append(3*depths[-1]+i)
    ideal, actual=dimension(depths)
    assert 0<actual<=ideal<Fraction(1,10**12)
    print("slow gaps checked, nonzero free positions through 40 stages")
