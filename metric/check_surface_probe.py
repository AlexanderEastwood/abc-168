"""Exact algebra behind the minimal-surface expansion test."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def rotation(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def det(U,V):
    return U[0]*V[1]-U[1]*V[0]


def gram(U,V):
    return ((dot(U,U),dot(U,V)),(dot(V,U),dot(V,V)))


def apply(A,m):
    return tuple(dot(row,m) for row in A)


def subtract(a,b):
    return tuple(x-y for x,y in zip(a,b))


def test(U,V,m,c,s):
    X = tuple(c*u+s*v for u,v in zip(U,V))
    Y = tuple(-s*u+c*v for u,v in zip(U,V))
    g,h = gram(U,V),gram(X,Y)
    assert det(U,V)==det(X,Y)
    assert g[0][0]+g[1][1]==h[0][0]+h[1][1]
    gap2 = (g[0][0]-g[1][1])**2+4*g[1][0]**2
    change = subtract(apply(h,m),apply(g,m))
    assert dot(change,change)==gap2*s*s*dot(m,m)
    r,k,sigma,gamma = Q(2,3),Q(3,5),Q(3,4),Q(7,8)
    b = sigma/(sigma+2*gamma*r)
    J = tuple(b*(m[0]*x+m[1]*y) for x,y in zip(X,Y))
    u,v = -2*dot(J,X),-2*dot(J,Y)
    assert (u,v)==tuple(-2*b*t for t in apply(h,m))
    # Symmetric difference is exact on the quadratic spatial source.
    def source(t):
        a,d,z = 1+t*u,1-t*u,t*v
        T = r*(a+d)
        S = T*T-r*r*(a*a+d*d+2*z*z)
        return (k*((sigma+gamma*T)*a-gamma*r*(a*a+z*z)-gamma*S/(4*r)),
                k*((sigma+gamma*T)*z-gamma*r*(a*z+d*z)))
    assert subtract(source(1),source(-1))==(2*k*sigma*u,2*k*sigma*v)


def constraints():
    # Pointwise part of the analytic initial-data construction.
    for K,C,y,z in product((-3,0,1),(1,3),(-2,0,4),(Q(0),Q(1,5))):
        r,k,rho = Q(2,3),Q(3,5),Q(7,8)
        x = (k*rho-r*K+z*z-y*C)/(y+C)
        assert r*K+x*y-z*z+C*(x+y)==k*rho


constraints()
count = 0
for U,V in [((0,0),(0,0)),((1,0),(0,1)),((1,1),(2,2)),((1,2),(3,-1))]:
    for m,i in product([(1,0),(0,1),(2,-3)],range(-10,11)):
        test(U,V,m,*rotation(Q(i,5)))
        count += 1
print("PASS pointwise constraints and",count,"exact ellipse and response checks")
