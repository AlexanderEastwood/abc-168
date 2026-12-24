"""Periodic metric checked directly with rational second derivatives."""
from fractions import Fraction as F
from itertools import product
from random import Random

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

D=range(4)
rng=Random(42817)

def val():
    return F(rng.randrange(-5,6),rng.randrange(1,5))
def pos():
    return 1+abs(val())

class Jet:
    def __init__(self,v,d=None,h=None):
        self.v=F(v)
        self.d=d if d is not None else [F()]*4
        self.h=h if h is not None else [[F()]*4 for _ in D]
    def __mul__(self,z):
        if not isinstance(z,Jet):
            z=Jet(z)
        return Jet(self.v*z.v,
                   [a*z.v+self.v*b for a,b in zip(self.d,z.d)],
                   [[self.h[i][j]*z.v+self.v*z.h[i][j]+self.d[i]*z.d[j]+
                     self.d[j]*z.d[i] for j in D] for i in D])
    __rmul__=__mul__
    def __add__(self,z):
        if not isinstance(z,Jet):
            z=Jet(z)
        return Jet(self.v+z.v,[a+b for a,b in zip(self.d,z.d)],
                   [[self.h[i][j]+z.h[i][j] for j in D] for i in D])
    __radd__=__add__

def trial(j,mismatch):
    a,p,K,s,t=pos(),pos(),pos(),val(),val()
    l=a*(j+2)+mismatch
    S=Jet(s,[1,0,0,0])
    T=Jet(t,[0,1,0,0])
    C=Jet(F(3,5),[0,0,0,-4*l/5])
    C.h[3][3]=-l*l*C.v
    for _ in range(j):
        C=C*S
    B=C+(-K)*T*T
    eta=[1,0,(-a)*S,0]
    zet=[0,1,a*T,0]
    g=[[B*eta[i]*eta[k]+(-1)*eta[i]*zet[k]+(-1)*zet[i]*eta[k]+
        (p if i==k>=2 else 0) for k in D] for i in D]
    X=[a*s,-a*t,1,0]
    q=[[(X[i]*X[k]+int(i==k==3))/p-int((i,k) in [(0,1),(1,0)])
        -B.v*int(i==k==1) for k in D] for i in D]
    for i,k in product(D,repeat=2):
        assert sum(q[i][r]*g[r][k].v for r in D)==int(i==k)
    def low(i,j,k):
        return (g[i][j].d[k]+g[i][k].d[j]-g[j][k].d[i])/2
    G=[[[sum(q[i][r]*low(r,j,k) for r in D) for k in D] for j in D] for i in D]
    def curvature(i,j,k,l):
        return ((g[i][l].h[j][k]+g[j][k].h[i][l]-g[j][l].h[i][k]-g[i][k].h[j][l])/2+
                sum(low(r,i,l)*G[r][j][k]-low(r,i,k)*G[r][j][l] for r in D))
    lap=(a*a*(j+2)**2-l*l)*C.v
    for i,k in product(D,repeat=2):
        ric=sum(q[m][n]*curvature(m,i,n,k)
                for m,n in product(D,repeat=2) if q[m][n])
        source=-K*(g[i][k].v-(p if i==k>=2 else 0))
        error=lap/(2*p)*(eta[i]*eta[k])
        assert ric==source-getattr(error,"v",error)
    assert curvature(0,3,0,3)==l*l*C.v/2

for j,bad in product((0,1,2,3,4,7,10,15),(0,1)):
    trial(j,bad)
print("PASS 16 direct inverse, Ricci and tidal tests including off-resonance cases")

count=0
for P,Q in product(range(1,8),repeat=2):
    rate=F(P,Q)
    for j in range(40):
        pair=rate*(j+2)
        assert (pair.denominator==1)==((j+2)%rate.denominator==0)
        count+=1
print("PASS",count,"resonance and derivative-order checks")
