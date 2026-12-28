#!/usr/bin/env python3
"""Independent near-cut test using a single negative path and a moment bound.
Every logical comparison is over exact rational numbers.
The input primes come from a local sieve. No external data is used.
"""
from fractions import Fraction as F
from math import prod, isqrt
from bisect import bisect_right

def primes(n):
    sieve = bytearray([1])*(n+1)
    for p in range(2,isqrt(n)+1):
        if sieve[p]:
            sieve[p*p::p]=bytes((n-p*p)//p+1)
    return [p for p in range(2,n+1) if sieve[p]]

edge = F(19,24)
def weight(p): return F((p-1)**2*(p+1),p**3)
def shift(p): return F(p,p-1)

def arm(p,q,x):
    def tent(y):
        return max(F(0),min(F(p-1,p)*(x-F(19,2)*y), ((F(19,2)+shift(p))*y-x)/p))
    return (F(q*(q-3),q*q-1)*tent(1)+tent(shift(q))/(q+1))/(p**6-p**4)
def core(q,x): return arm(11,q,x)-arm(q,11,x)

def border(q,ps):
    """Take successive primes until the next one would leave the open band.
    Fill remaining room greedily with two later primes where possible."""
    i=bisect_right(ps,q)
    items=[]
    f=F(1)
    while f*weight(ps[i]) > edge:
        items.append(ps[i])
        f*=weight(ps[i])
        i+=1
    # First excluded prime witnesses the change of feasibility.
    assert f*weight(ps[i]) <= edge < f
    for _ in range(2):
        lo,hi=i,len(ps)
        while lo+1<hi:
            m=(lo+hi)//2
            if f*weight(ps[m]) <= edge: lo=m
            else: hi=m
        if hi==len(ps): break
        assert f*weight(ps[hi-1]) < edge < f*weight(ps[hi])
        items.append(ps[hi])
        f*=weight(ps[hi])
        i=hi
    return items,f

def check(q,ps):
    items,f=border(q,ps)
    assert items and items[0]>q and items==sorted(set(items))
    assert f==prod(map(weight,items)) and edge<f
    x=(12+F(19,2)/f)/2
    assert F(19,2)<f*x<x<12 and core(q,f*x)>0
    # Dividing each fold by its positive sum makes shifts independent
    # with P(shift) = 1/(p-2). A single exact path gives a negative term.
    y=x
    prob=F(1)
    count=0
    for p in items:
        if y>F(115,10):
            y/=shift(p)
            prob/=p-2
            count+=1
        else: prob*=F(p-3,p-2)
    assert F(114,10)<y<=F(115,10)
    negative=-prob*core(q,y)
    assert isinstance(core(q,f*x), F) and isinstance(negative, F)
    # For every z>0 the positive part is bounded by 10^-7:
    # the left arm's tent peak is t/11 with t<=127/126 and
    # its two coefficients sum to at most 1 before division by 11^6-11^4.
    # The positive part vanishes for z>=b as both left tents end at b or earlier.
    b=F(106,10)*shift(q)
    assert F(127,126)/11/(11**6-11**4)<F(1,10**7)
    # If W is the product of selected shifts, Markov at k=5q gives
    # P(x/W<b) <= (b/x)^k E(W^k). Round each moment factor upwards.
    k=5*q
    scale=10**100
    upper=scale
    for p in items:
        factor=1+(shift(p)**k-1)/(p-2)
        upper=-((-upper*factor.numerator)//factor.denominator)
    # Round the base of the final power outward, too. This avoids raising
    # the enormous numerator and denominator of the exact x to the kth power.
    ratio=b/x
    rounded=F(-((-10**16*ratio.numerator)//ratio.denominator),10**16)
    assert 0<ratio<=rounded<1
    positive=F(upper,scale*10**7)*rounded**k
    assert 0<positive<negative
    print('q',q,'card',len(items),'last primes',items[-3:],
          'F-19/24','%.6e'%float(f-edge),'12-x','%.6e'%float(12-x),
          'shifted',count,'positive bound / one negative magnitude','%.6e'%float(positive/negative))

if __name__=='__main__':
    ps=primes(5_000_000)
    for q in (127,131,137,149,151,179,199,251):
        assert q in ps
        check(q,ps)
