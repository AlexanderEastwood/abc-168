"""Longitudinal wave and time-average identities with rational data."""
from fractions import Fraction as Q
from random import Random

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

gen=Random(816)
def val():
    return Q(gen.randrange(-23,24),gen.randrange(1,17))

def pos():
    return 1+abs(val())

for _ in range(96):
    r,C,D,f=pos(),pos(),pos(),pos()
    fp=val()
    G=C*r*r+2*D
    Gp=2*C*r
    c=2*D/G
    alpha=r*r/(2*G)
    ad=f*(2*r*G-r*r*Gp)/(2*G**2)
    y,t,z,zz,tz= [val() for j in range(5)]
    tt=zz+f*Gp/G*t-2*f*G/r**4*y
    R=alpha*z
    Rd=ad*z+alpha*tz
    Rz=alpha*zz
    Z=-alpha*t/f
    Zd=-(ad*t+alpha*tt)/f+alpha*t*fp/f
    Zz=-alpha*tz/f
    # S = r^4 [partial_r(f Z/r^2) + partial_z(R/(fr^2))].
    flux=r*r*(fp*Z+Zd)-2*r*f*Z+r*r*Rz/f
    assert flux==y
    assert (-Rd+f*Zz+fp*R)/2==alpha*(-tz+(fp/2-c*f/r)*z)
    assert (f*Zd-Rz)/2==alpha*(-zz+(fp/2-f/r)*t+f*G/r**4*y)
print("PASS 96 flux, wave and trace-free shape identities")

# Real Fourier fields stored as pairs of sine and cosine coefficients.
# Inner products are circle means multiplied by two.
def dz(a):
    return [(k*y,-k*x) for k,(x,y) in enumerate(a,1)]

def plus(a,b,c=Q(1)):
    return [(x+c*z,y+c*w) for (x,y),(z,w) in zip(a,b)]

def pair(a,b):
    return sum(x*z+y*w for (x,y),(z,w) in zip(a,b))

for length in range(1,16):
    for _ in range(4):
        a=val()
        y=[(val(),val()) for _ in range(length)]
        t=[(val(),val()) for _ in range(length)]
        z=dz(y)
        tz=dz(t)
        zz=dz(z)
        tt=zz
        U=plus(tz,z,-a/2)
        V=plus(zz,t,-a/2)
        total=pair(tz,tz)+pair(z,dz(tt))-2*a*pair(z,tz)-a*a/4*(pair(t,t)+pair(y,tt))
        assert pair(U,U)-pair(V,V)==total
print("PASS 60 complete periodic primitive identities")
