"""Null-line rotations and the weighted Hessian estimate."""
from fractions import Fraction as F
from math import log, pi, sin, cos
from random import Random
from itertools import product

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

rng=Random(71421)
def val():
    return F(rng.randrange(-9,10),rng.randrange(1,7))
def vec():
    return (val(),val())
def unit(t):
    return ((1-t*t)/(1+t*t),2*t/(1+t*t))
def rot(x):
    return (-x[1],x[0])
def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]
def outer(u,v):
    return [[u[i]*v[j] for j in (0,1)] for i in (0,1)]
def plus(*A):
    return [[sum(a[i][j] for a in A) for j in (0,1)] for i in (0,1)]
def scale(x,A):
    return [[x*a for a in row] for row in A]
def trace(A):
    return A[0][0]+A[1][1]
def det(A):
    return A[0][0]*A[1][1]-A[1][0]*A[0][1]
def mul(A,B):
    return [[sum(A[i][l]*B[l][j] for l in (0,1)) for j in (0,1)] for i in (0,1)]
def inv(A):
    return scale(1/det(A),[[A[1][1],-A[0][1]],[-A[1][0],A[0][0]]])
I=[[1,0],[0,1]]
def tf(A):
    return plus(A,scale(-trace(A)/2,I))
def sym(u,v):
    return plus(outer(u,v),outer(v,u))

def check():
    k,l=unit(val()),unit(val())
    while not dot(rot(k),l):
        l=unit(val())
    t,h=vec(),vec()
    # b is proportional to the symmetrized product of covectors killing
    # the first and the second null direction respectively.
    b=sym(rot(k),rot(l))
    U=[]
    for i in (0,1):
        z=plus(scale(-t[i],sym(k,rot(l))),scale(-h[i],sym(rot(k),l)),scale(val(),b))
        U.append(tf(scale(F(1,2),mul(inv(b),z))))
    G=[[trace(mul(a,d)) for d in U] for a in U]
    assert G==scale(-1/dot(rot(k),l)**2,sym(t,h))
    r=1+abs(val())
    sigma=F(2,3)/r**2 if rng.randrange(2) else F(3,7)/r**2
    c=1-sigma*r**2
    H=plus(scale(c/(2*r),tf(G)),scale(val(),I))
    J2=(c/r)**2*dot(t,t)*dot(h,h)/dot(rot(k),l)**4
    assert J2==sum(x*x for row in H for x in row)-2*det(H)
    # Chain rule with w=log sqrt(p), r_w=cr, Z=1/r+sigma*r.
    assert (sigma-1/r**2)*c*r==-c*c/r
    assert 2*(c*r)**2/r**3+(sigma-1/r**2)*(3*c*c-2*c)*r==(4-3*c)*c*c/r

for _ in range(80):
    check()
print("PASS 80 exact null Gram, Hessian and change of variable identities")

# Square scalar test. Reduce the y integral analytically, then check two
# consecutive estimates of the log coefficient by midpoint quadrature.
# int_0^{2pi} dy / (A + sin(y)^2) = 2pi / sqrt(A(A+1)).
def energy(e):
    n=8192
    s=0.
    for i in range(n):
        x=(i+0.5)*2*pi/n
        A=e*e+sin(x)**2
        s+=cos(x)**2/(A*(A+1))**0.5
    return (2*pi)**2*2*s/n
E=[energy(2.**-i) for i in (4,5,6)]
for i in (0,1):
    assert abs((E[i+1]-E[i])/log(2)/(16*pi)-1)<0.01
print("PASS two scalar quadrature checks of the logarithmic coefficient")
