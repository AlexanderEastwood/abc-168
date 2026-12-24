"""Exact warp, vacuum curvature and transverse-force identities."""
from random import Random
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Use Python without -O.")

rng = Random(699)
def pos():
    return Q(rng.randint(1,79),rng.randint(1,67))

for _ in range(256):
    r,L,b,beta=pos(),pos(),pos(),pos()
    slope=(1-r)/L
    for u in (Q(0),L*Q(rng.randint(1,99),100),L):
        D=r+slope*u
        P=u/D
        dP=r/D**2
        ddP=-2*slope*r/D**3
        assert D>0 and dP>0 and 0<=P<=L
        assert 2*slope*dP+D*ddP==0
        if not u:
            assert P==0 and D*dP==1
        if u==L:
            assert P==L and D*dP==r
    k=(b*dP)**2
    def H(x,y):
        return -k*(x*x-y*y)-2*beta*(x**3-3*x*y*y)
    x,y,s=pos(),pos(),pos()
    # Centered second differences are exact on cubics.
    dxx=(H(x+s,y)-2*H(x,y)+H(x-s,y))/s**2
    dyy=(H(x,y+s)-2*H(x,y)+H(x,y-s))/s**2
    assert dxx+dyy==0 and dyy/2==k+6*beta*x>0
    assert H(x,s)==H(x,-s) and H(x,0)==-k*x*x-2*beta*x**3
print("Endpoint slopes, transverse Laplacian and defocusing: 256 rational trials")
