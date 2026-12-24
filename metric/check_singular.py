"""Rational checks of the singular-endpoint and angular transport identities."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from random import Random

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

rng = Random(313)
def val():
    return Q(rng.randrange(-19,20),rng.randrange(1,14))


class Jet:
    """Truncate at quadratic order, using Taylor coefficients."""
    def __init__(self,x,y=0,z=0):
        self.x,self.y,self.z = Q(x),Q(y),Q(z)
    def __add__(self,o):
        o = jet(o)
        return Jet(self.x+o.x, self.y+o.y, self.z+o.z)
    __radd__ = __add__
    def __mul__(self,o):
        o = jet(o)
        return Jet(self.x*o.x, self.x*o.y+self.y*o.x,
                   self.x*o.z+self.y*o.y+self.z*o.x)
    __rmul__ = __mul__
    def inv(self):
        return Jet(1/self.x,-self.y/self.x**2,self.y**2/self.x**3-self.z/self.x**2)
    def deriv(self):
        return Jet(self.y,2*self.z)
def jet(x):
    return x if isinstance(x,Jet) else Jet(x)


for i in range(1,101):
    r = Jet(1+abs(val()),1)
    f = Jet(Q(i,10),val(),val())
    K = Q(i,3)
    y = Jet(val(),val(),val())
    w = y*f.inv()
    H = f*f*w.deriv()
    assert H.x == f.x*y.y-f.y*y.x
    assert H.y == 2*(f.x*y.z-f.z*y.x)
    q = (1+K)*r.inv()*r.inv()*f.inv()
    residual = H.y+K*y.x/r.x**2
    assert residual/f.x == 2*y.z+q.x*y.x-(2*f.z/f.x+1/(r.x**2*f.x))*y.x
    U = Jet(val(),val(),val())
    u = U*f.inv()*f.inv()
    check = f.x**3*(f*u.deriv()).y
    assert check == 2*f.x**2*U.z-3*f.x*f.y*U.y+(4*f.y**2-4*f.x*f.z)*U.x
print("PASS 100 mode, energy and singular-coefficient identities")


# Fourier check of the projected quadratic form in arbitrary axes.
# Frequencies are integer pairs. Factor i^4=1 is included in the formulas.
def dot(a,b):
    return sum(i*j for i,j in zip(a,b))
def rotate(a):
    return -a[1],a[0]

total = 0
for a,b in product(product(range(-3,4), repeat=2),repeat=2):
    n = (a[0]+b[0], a[1]+b[1])
    J = rotate(n)
    # Hessian contraction of 2 db db - |db|^2 I with frequencies a,b
    left = 2*dot(n,a)*dot(n,b)-dot(n,n)*dot(a,b)
    # Difference of transverse and longitudinal squares of J grad b.
    projected = dot(J,rotate(a))*dot(J,rotate(b))-dot(n,rotate(a))*dot(n,rotate(b))
    assert left == projected
    # 2 div(grad b * Delta b), symmetrized in a,b
    assert left == dot(n,a)*dot(b,b)+dot(n,b)*dot(a,a)
    total += 1
print("PASS", total, "rotated mode pairs and transport contractions")

# Moment sequence for a nontrivial discrete test distribution.
M = [factorial(i)+sum(Q(k**(i+6),3**k) for k in range(1,40)) for i in range(41)]
assert all(M[i]**2<=M[i-1]*M[i+1] for i in range(1,40))
assert all(M[i]*M[j]<=M[0]*M[i+j] for i in range(41) for j in range(41-i))
print("PASS moment log-convexity and product bounds through order 40")
