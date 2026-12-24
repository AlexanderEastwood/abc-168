"""Check the chord comparison on Hilbert models and finite polygons."""
from fractions import Fraction as Q
from math import asin, cos, floor, pi, sin, sqrt
from random import Random

if not __debug__:
    raise RuntimeError("Run without optimization.")

rng = Random(3305)


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def unit():
    # Rational inverse stereographic coordinates in the five-dimensional space.
    z = [Q(rng.randint(-10,10),6) for _ in range(4)]
    r = dot(z,z)
    x = [2*t/(1+r) for t in z]+[(1-r)/(1+r)]
    assert dot(x,x)==1
    return x


def scale(t,x):
    return [t*z for z in x]


def outer(x):
    return [z*w-Q(i==j,5) for i,z in enumerate(x) for j,w in enumerate(x)]


def sqdist(x,y):
    return sum((a-b)**2 for a,b in zip(x,y))


def model_distance2(a,t,x,s,y):
    return (a*a*sqdist(scale(t,x),scale(s,y))+
            (1-a*a)*sqdist(scale(t,outer(x)),scale(s,outer(y)))/2)


for _ in range(256):
    x,y = unit(),unit()
    a = Q(rng.randint(1,64),64)
    s,t = [Q(rng.randint(0,32),32) for _ in range(2)]
    c = dot(x,y)
    chord2 = sqdist(x,y)
    d2 = model_distance2(a,1,x,1,y)
    assert d2==chord2*(a*a+(1-a*a)*(1+c)/2)
    assert max(0,2*a-1)**2*chord2<=d2<=chord2
    assert model_distance2(a,1,x,1,scale(-1,x))==4*a*a
    assert sqdist(scale(t,outer(x)),scale(s,outer(y)))==Q(4,5)*(t-s)**2+2*t*s*(1-c*c)
    interior2 = sqdist(scale(t,x),scale(s,y))
    image2 = model_distance2(a,t,x,s,y)
    assert a*a*interior2<=image2<=interior2
    # The radial geodesic interpolation has constant matrix part.
    gap2 = (1-a*a)*sqdist(outer(x),scale(t,outer(x)))/2
    assert gap2<=(1-t*t)*(1-a*a)
    if a==1:
        assert d2==chord2 and image2==interior2 and gap2==0
print("Rational sphere, antipodal and interior comparisons: 256 pairs in R^5")

# Numerical checks of the angular residual inequality on the control family.
cases = 0
for a in (0.125,0.5,0.51,0.8,0.99,1.0):
    def price(theta):
        return 2*sin(theta/2)*sqrt(a*a+(1-a*a)*cos(theta/2)**2)

    for j in range(1,257):
        theta = pi*j/257
        m = floor(pi/theta)
        r = max(0,pi-m*theta)
        measured = price(theta)
        refined = 2*m*asin(min(1,measured/(2*a))) + r/a
        # The refined inequality is analytic; numerical comparisons here
        # are floating-point consistency checks only.
        assert refined>=pi-1e-10
        implied = 2*a*sin(max(0,theta-r/m*(1/a-1))/2)
        assert implied<=measured+1e-10
        assert implied+1e-10>=max(0,2*a-1)*2*sin(theta/2)
        cases += 1
    for m in range(2,65):
        assert price(pi/m)+1e-12>=price(pi)*sin(pi/(2*m))
print("Residual angular comparison checked at",cases,"numerical parameter pairs")
print("Antipodal polygon bound tested for half-polygons with 2 to 64 sides")

# Use rational half-angle tangents for crossing chords. Here r=tan(theta/2),
# s=tan(alpha/2), so t=(r+s)/(2r) by the half-angle formula.
for i in range(1,48):
    r = Q(i,7)
    s = r*Q(1+i%11,12)
    t = (r+s)/(2*r)
    def circle(q):
        return ((1-q*q)/(1+q*q),2*q/(1+q*q))
    a,b,c = circle(Q(0)),circle(s),circle(r)
    d = (b[0]*c[0]-b[1]*c[1], b[0]*c[1]+b[1]*c[0])
    for j in range(2):
        assert (1-t)*a[j]+t*c[j]==t*b[j]+(1-t)*d[j]
    def gap(x,y):
        return sqdist(x,y)-model_distance2(Q(2,3),1,x,1,y)
    lhs = gap(a,b)+(1-t)/(2*t)*gap(a,d)+t/(2*(1-t))*gap(b,c)
    assert 0<=lhs<=gap(a,c)
print("Crossing fractions and squared shortfall comparison: 47 rational quadrilaterals")

# The crossing recurrence also allows exact checks using rational
# tan(h/2). Only the endpoint b_m=1 needs m*h=pi.
for denom in range(8,48):
    q = Q(1,denom)
    cot, sin2, barrier = {}, {}, {}
    c,s = Q(1),Q(0)
    for i in range(1,12):
        # c + i*s represents exp(i*angle) up to positive scaling.
        c,s = c-q*s,s+q*c
        assert c>0 and s>0
        cot[i] = c/s
        sin2[i] = s*s/(c*c+s*s)
        barrier[i] = 1-i*q*cot[i]
    assert barrier[1]==0
    for i in range(2,11):
        coefficient = 1-sin2[1]/sin2[i]
        assert 0<coefficient<1
        assert barrier[i]==coefficient*(barrier[i-1]+barrier[i+1])/2
        # The control model's normalized gap is proportional to sin2.
        assert sin2[i]>=(1-coefficient)*sin2[1]+coefficient*(sin2[i-1]+sin2[i+1])/2
print("Discrete comparison sequence and control profile: 360 exact rational recurrences")
