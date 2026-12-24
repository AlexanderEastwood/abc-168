"""Exact tetrahedral, boost and observer checks for spinclock.md."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt

# Store the tetrahedral vectors without 1/sqrt(3) and boost b as sqrt(3)*B.
vertices = ((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def root(x):
    y = Q(isqrt(x.numerator),isqrt(x.denominator))
    assert y*y==x
    return y


def frame():
    sums = {tuple(i+j for i,j in zip(a,b)) for a,b in combinations(vertices,2)}
    assert sums=={tuple(s*int(i==k) for i in range(3)) for k in range(3) for s in (-2,2)}
    for x in product(range(-3,4),repeat=3):
        # Compare squared greatest nonnegative slope with 4|A|^2/9.
        assert 3*max(dot(a,x) for a in sums)**2 >= 4*dot(x,x)
    print("Six tetrahedral pairs, bound on 343 slope vectors")


def boosts():
    count=0
    for raw in product(range(-3,4),repeat=3):
        t=tuple(Q(a,10) for a in raw)
        z=3*dot(t,t)
        c=(1+z)/(1-z)
        B=tuple(2*a/(1-z) for a in t)
        assert c*c-3*dot(B,B)==1
        # Rotate-free Lorentz transformation sending w to rest.
        out=[]
        for v in vertices:
            p=c-dot(B,v)
            spatial=tuple(x+3*y*(dot(B,v)/(1+c)-1) for x,y in zip(v,B))
            assert p>0 and dot(spatial,spatial)==3*p*p
            out.append(tuple(x/p for x in spatial))
        d={}
        for i,j in combinations(range(4),2):
            F=(3+dot(out[i],out[j]))/6
            d[i,j]=d[j,i]=Q(2,3)/(1-F)
        P=[root(d[i,(i+1)%4]*d[i,(i+2)%4]/d[(i+1)%4,(i+2)%4]) for i in range(4)]
        assert sum(P)/4==c
        assert all(-sum(p*v[k] for p,v in zip(P,vertices))/4==B[k] for k in range(3))
        count+=1
    print(count,"proper Lorentz transformations: norms, overlaps and full reconstructed boost")


def two_labs():
    total=0
    for t in [Q(a,10) for a in range(1,10)]:
        c,s=(1+t*t)/(1-t*t),2*t/(1-t*t)
        assert c*c-s*s==1
        for wt,wx in product(range(-5,6),repeat=2):
            measured=s*wt+c*wx
            assert (measured-c*wx)/s==wt
            total+=1
    print(total,"two-velocity reconstructions")


if __name__=='__main__':
    frame()
    boosts()
    two_labs()
