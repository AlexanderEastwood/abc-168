"""Exact finite group distances and circle gaps for ratehopf.md."""
from fractions import Fraction as Q


if not __debug__:
    raise RuntimeError("Use Python without -O.")


def canonical(a,b,c,d):
    t=a%49,b%49,c%49,d%49
    return min(t,tuple(-i%49 for i in t))


def breadth():
    seen={(1,0,0,1)}
    fringe=seen.copy()
    sizes=[]
    while fringe:
        sizes.append(len(fringe))
        layer=set()
        for a,b,c,d in fringe:
            layer.update([canonical(a,b,c+2*a,d+2*b),
                          canonical(c,d,a+2*c,b+2*d),
                          canonical(c,d,2*c-a,2*d-b)])
        fringe=layer-seen
        seen|=fringe
    return sizes


sizes=breadth()
assert len(sizes)==14 and sum(sizes)==115248
print("Forward distance counts:",*sizes)


def multiply(z,w):
    a,b=z
    c,d=w
    return a*c-b*d,a*d+b*c


def power(z,n):
    if n<0:
        z=(z[0],-z[1])
        n=-n
    val=(1,0)
    while n:
        if n%2:
            val=multiply(val,z)
        z=multiply(z,z)
        n//=2
    return val


def ceiling(x):
    return -(-x.numerator//x.denominator)


A,B=(5,12),(15,8)
def sq_gap(m,n):
    r,s=multiply(power(A,98*m),power(B,98*n))
    denom=13**abs(98*m)*17**abs(98*n)
    assert r*r+s*s==denom*denom
    return 2-2*Q(r,denom)


def block(d):
    if d==0:
        gap=Q(4)
    else:
        gap=min(sq_gap(i,j) for i in range(-d,d+1)
                for j in range(-d,d+1) if 0<abs(i)+abs(j)<=d)
    assert 0<gap<=4
    return ceiling(Q(8*3*5960**2)/gap)


for d in (0,1,2,3,4,5,10):
    print("Degree",d,"steps per factor of two:",block(d))
assert block(1)==275300695 and block(2)==87957537116
assert 200*115248 < 2**25
