"""Exact inverse and Ricci tensor in the periodic chart, including mixed powers."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

D=range(4)

# Same second-derivative arithmetic as check_boost.py.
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

powers=[]
q,m=3,2
for _ in range(120):
    assert q*q-2*m*m==1
    powers.append((q,m))
    q,m=3*q+4*m,2*q+3*m
assert [q-1 for q,m in powers[:3]]==[2,16,98]
print("PASS 120 Pell modes and first three orders")

def trial(s,t,n,bad):
    S,T=Jet(s,[1,0,0,0]),Jet(t,[0,1,0,0])
    C,A1,A2=Jet(0),Jet(0),Jet(0)
    for q,m in powers[:n]:
        # At a point of a real sinusoid with prescribed value and slope.
        l2=2*m*m+bad
        z,dz=F(3,5),F(-4,3)
        Z=Jet(z,[0,0,0,dz])
        Z.h[3][3]=-l2*z
        M=Jet(-dz,[0,0,0,l2*z])
        M.h[3][3]=l2*dz
        for _ in range(q-1):
            Z,M=Z*S,M*S
        C,A1,A2=C+Z,A1+M,A2+q*Z
    act=s*A2.d[0]+A2.v-A1.d[3]
    assert act==(1-bad)*C.v
    K=F(1,2)
    B=K*C*C+(-K)*T*T
    eta=[1,0,(-1)*S,0]
    zet=[0,1,T+(-1)*A1,(-1)*A2]
    g=[[B*eta[i]*eta[k]+(-1)*eta[i]*zet[k]+(-1)*zet[i]*eta[k]+
        int(i==k>=2) for k in D] for i in D]
    X,Y=[s,A1.v-t,1,0],[0,A2.v,0,1]
    inv=[[X[i]*X[k]+Y[i]*Y[k]-int((i,k) in [(0,1),(1,0)])
        -B.v*int(i==k==1) for k in D] for i in D]
    for i,k in product(D,repeat=2):
        assert sum(inv[i][r]*g[r][k].v for r in D)==int(i==k)
    def low(i,j,k):
        return (g[i][j].d[k]+g[i][k].d[j]-g[j][k].d[i])/2
    G=[[[sum(inv[i][r]*low(r,j,k) for r in D) for k in D] for j in D] for i in D]
    def curvature(i,j,k,l):
        return ((g[i][l].h[j][k]+g[j][k].h[i][l]-g[j][l].h[i][k]-g[i][k].h[j][l])/2+
                sum(low(r,i,l)*G[r][j][k]-low(r,i,k)*G[r][j][l] for r in D))
    residual=[]
    for i,k in product(D,repeat=2):
        ric=sum(inv[m][n]*curvature(m,i,n,k) for m,n in product(D,repeat=2) if inv[m][n])
        source=-K*(g[i][k].v-int(i==k>=2))
        residual.append(ric-source)
    assert any(residual)==bool(bad)

for s,n,bad in product((F(2,3),F(-1,2)),(1,2,3),(0,1)):
    trial(s,F(3,4),n,bad)
trial(F(0),F(0),3,0)
print("PASS 13 periodic inverse, curl and Ricci tests including mismatched frequencies")


# Rational nonsquare d=A/B and a norm-one multiplier for D=A*B.
count=0
for A,B,P,Q in ((1,2,3,2),(3,2,5,2),(5,1,9,4),(7,3,55,12),(3,5,4,1)):
    assert P*P-A*B*Q*Q==1
    q,m=3,1
    norm=B*q*q-A*m*m
    assert norm>0
    for _ in range(50):
        old=q
        q,m=P*q+A*Q*m,B*Q*q+P*m
        assert q>old and B*q*q-A*m*m==norm
        count+=1
print("PASS",count,"rational nonsquare recurrences")
