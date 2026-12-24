"""Exact first derivatives of the five return observables at the cubic pulse."""
from fractions import Fraction as Q
from itertools import permutations
from math import prod
from random import Random

if not __debug__:
    raise RuntimeError("Run without optimization.")

rng = Random(5351)
n = 5


def pos():
    return Q(rng.randint(1, 23), rng.randint(1, 29))


def signed():
    return Q(rng.randint(-17, 17), rng.randint(1, 19))


class Jet:
    """Value and five first derivatives, all rational."""
    def __init__(self, x, dx=(0,)*n):
        self.x = Q(x)
        self.dx = tuple(map(Q, dx))

    def __add__(self, other):
        t = jet(other)
        return Jet(self.x+t.x, [a+b for a,b in zip(self.dx,t.dx)])

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.x, [-a for a in self.dx])

    def __sub__(self, other):
        return self+(-jet(other))

    def __rsub__(self, other):
        return jet(other)+(-self)

    def __mul__(self, other):
        t = jet(other)
        return Jet(self.x*t.x, [a*t.x+self.x*b for a,b in zip(self.dx,t.dx)])

    __rmul__ = __mul__

    def __truediv__(self, other):
        t = jet(other)
        return self*Jet(1/t.x, [-a/(t.x*t.x) for a in t.dx])

    def __rtruediv__(self, other):
        return jet(other)/self

    def __pow__(self, k):
        assert isinstance(k,int) and k>0
        return Jet(self.x**k, [k*self.x**(k-1)*a for a in self.dx])

    def root(self, positive):
        assert positive>0 and positive**2==self.x
        return Jet(positive, [a/(2*positive) for a in self.dx])


def jet(v):
    return v if isinstance(v,Jet) else Jet(v)


def var(i, x):
    return Jet(x, [int(i==j) for j in range(n)])


def det(rows):
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
               * prod(rows[i][p[i]] for i in range(n)) for p in permutations(range(n)))


for trial in range(64):
    L,r0,g,s0 = pos(),pos(),pos(),pos()
    # Mass and first moment of a translated even bump produce f(L)=0, f'(L)=-r.
    mass = 1+r0
    center = r0*L/mass
    assert 0<center<L and L-mass*(L-center)==0 and 1-mass==-r0

    r,a,h4,h5,s = [var(i,x) for i,x in enumerate((r0,0,0,0,s0))]
    h = L*g*g
    # H3 may depend on r. Use H4,H5 themselves as local coordinates.
    H = {3:h+signed()*(r-r0), 4:h4, 5:h5}
    C = sum((j-2)*v for j,v in H.items())
    J = sum(j*v for j,v in H.items())
    # Differentiating the j*eta^(j-1) Wronskian factor at eta=1.
    Jray = sum(j*(j-1)*v for j,v in H.items())
    K = Jray-J
    assert K.x==3*h and K.dx[2:4]==(8,15)

    # Analytic or smooth continuation in a can add arbitrary first-order
    # terms without affecting the determinant. Test this explicitly.
    c = C/L + a*signed()                  # epsilon^2/a^3
    b = r + a*signed()                    # minus final slope divided by a
    gap = J/r**2 + a*signed()             # (L-L_a)/a
    raygap = K/r**2 + a*signed()          # (L_a-L_ray)/a
    La = L-a*gap
    F = (b*b+a*c)/(1+a*c)
    # atan(sqrt(x))/sqrt(x) has jet 1-x/3 at x=0.
    w = 1-a*c/3 + (1-a*c/(3*b*b))/b
    q = 4*c*w*w                          # Theta^2/a
    R = (1+F.root(r0))**2*gap/(La*q)
    S = F*(1+a*c)*raygap/(2*c*La)
    # Theta^3/T, with T=s*epsilon*L_a and positive w.
    strength = 8*c*w**3/(s*La)
    values = [F,a*q,R,S,strength]
    assert [v.x for v in values]==[r0*r0,0,Q(3,4),Q(3,2),8*h*(1+1/r0)**3/(L*L*s0)]
    assert R.dx[2:4]==(-2/(4*h),-4/(4*h))
    assert S.dx[2:4]==(2/(2*h),6/(2*h))
    assert det([v.dx for v in values])==r0*q.x*strength.x/(h*h*s0)>0

    # Pull back the scaled pulse. Check the null and transverse terms together.
    e,du,dv,dx,dy,H0 = [pos() for _ in range(6)]
    dU,dV = s0*e*du,s0*dv/e
    assert (-2*dU*dV+(s0*dx)**2+(s0*dy)**2+H0*dU**2/e**2
            ==s0**2*(-2*du*dv+dx*dx+dy*dy+H0*du**2))
print("Bump moments, focus shifts and pulse rescaling: 64 rational trials")
print("All five normalized values and full Jacobian determinants verified")
