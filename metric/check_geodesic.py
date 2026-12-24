"""Test the noncoordinate Ricci equations using independent rational coordinate jets."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_beam import curvature, zero, inverse

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

rng = Random(383012)
axes = range(4)
angular = (2,3)
origin = (0,0,0,0)


class Jet(dict):
    """Taylor coefficients, keeping degree <= 3 at the coordinate origin."""
    def __init__(self,data):
        super().__init__(data if isinstance(data,dict) else {origin: Q(data)})

    def __add__(self,b):
        out = Jet(self)
        for k,t in Jet(b).items():
            out[k] = out.get(k,0)+t
        return out

    __radd__ = __add__

    def __mul__(self,b):
        out = Jet({})
        b = Jet(b)
        for i,x in self.items():
            for j,y in b.items():
                if sum(i)+sum(j)<=3 and x and y:
                    k=tuple(i[p]+j[p] for p in axes)
                    out[k]=out.get(k,0)+x*y
        return out

    __rmul__ = __mul__

    def __sub__(self,b):
        return self+(-1)*b

    def diff(self,i):
        return Jet({tuple(a[j]-(j==i) for j in axes): t*a[i]
                    for a,t in self.items() if a[i]})

    def val(self):
        return self.get(origin,Q(0))


def variable(i):
    return Jet({tuple(int(k==i) for k in axes):Q(1)})


def randpoly(indices):
    f=Jet(Q(rng.randrange(-8,9),5))
    for j in range(2):
        for i in indices:
            for n in (1,2,3):
                t=variable(i)*Q(rng.randrange(-5,6),7)
                for _ in range(n-1):
                    t=t*variable(rng.choice(indices))
                f=f+t
    return f


def check(fixed):
    A=[randpoly((0,2,3)) for _ in angular]
    W=[randpoly(axes) for _ in angular]
    if fixed:
        A=[Jet(0), Q(6,7)*variable(2)]
        W=[Jet(0),Jet(0)]
    H=randpoly(axes)
    def D(i,f):
        return f.diff(i+2)-A[i]*f.diff(0)
    n=(D(0,A[1])-D(1,A[0]))*Q(1,2)
    v=variable(1)+Q(4,5)
    p=v*v+n*n
    eta=[Jet(1),Jet(0),*A]
    w=[Jet(0),Jet(-1),*W]
    g,dg,ddg=zero(4,4),zero(4,4,4),zero(4,4,4,4)
    for i,j in product(axes,repeat=2):
        h=H*eta[i]*eta[j]+eta[i]*w[j]+w[i]*eta[j]+p*int(i==j and i>=2)
        g[i][j]=h.val()
        for k in axes:
            dh=h.diff(k)
            dg[k][i][j]=dh.val()
            for l in axes:
                ddg[k][l][i][j]=dh.diff(l).val()
    R,_=curvature(g,dg,ddg)
    gu=inverse(g)
    assert R[1][1]==0
    V,N,P=v.val(),n.val(),p.val()
    for i in (0,1):
        j=1-i
        sign=1-2*i
        assert gu[1][i+2]*P==W[i].val()
        assert gu[0][i+2]*P==-A[i].val()
        assert gu[i+2][i+2]*P==1
        expected=(
            -W[i].diff(1).diff(1).val()/2
            -2*N*sign*W[j].diff(1).val()/P
            +((V**2-N**2)*W[i].val()+2*N*V*sign*W[j].val())/P**2
            +(-V*A[i].diff(0).val()+N*sign*A[j].diff(0).val())/P
            +(2*N*V*D(i,n).val()-(V**2-N**2)*sign*D(j,n).val())/P**2)
        assert R[1][i+2]-A[i].val()*R[1][0]==expected
        if fixed:
            mixed=R[0][i+2]-A[i].val()*R[0][0]
            assert mixed==-D(i,H.diff(1)).val()/2+N*sign*D(j,H).val()/P
            angular_ric=R[i+2][i+2]-2*A[i].val()*R[0][i+2]+A[i].val()**2*R[0][0]
            assert angular_ric==V*H.diff(1).val()+(V**2-N**2)*H.val()/P


for fixed in (True,False):
    for _ in range(14):
        check(fixed)
print("PASS 28 Ricci tests in coordinate jets including nonconstant twist")

for i in range(1,51):
    n,v=Q(i,17),Q(25-i,20)
    p=v*v+n*n
    assert (v*v-n*n)**2+(2*n*v)**2==p*p
    assert p/(1+(v/n)**2)==n*n
    b=Q(i-26,25)
    c=Q(5,3)
    f=(b*b-1)/c
    t=c/(1-b)
    assert f*t+b==-1 and f*t*t+2*b*t+c==0
print("PASS 50 transverse determinants, twist recovery and null shifts")
