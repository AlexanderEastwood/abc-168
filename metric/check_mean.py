"""Coordinate checks for mean shifts at arbitrary longitudinal frequency."""
from fractions import Fraction as Q
from itertools import product
from random import Random
def zero(*shape):
    return [zero(*shape[1:]) for _ in range(shape[0])] if shape else Q(0)

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

rng=Random(884)
def val():
    return Q(rng.randint(-37,37),17)
def positive():
    return 1+abs(val())

class Jet:
    # Taylor polynomial in two variables r,z through total order two, storing derivatives.
    def __init__(self,x,dr=0,dz=0,rr=0,rz=0,zz=0):
        self.x=Q(x)
        self.d=tuple(map(Q,(dr,dz)))
        self.dd=((Q(rr),Q(rz)),(Q(rz),Q(zz)))
    def __add__(self,v):
        v=jet(v)
        return Jet(self.x+v.x,*(i+j for i,j in zip(self.d,v.d)),
                   *(self.dd[i][j]+v.dd[i][j] for i,j in ij))
    __radd__=__add__
    def __neg__(self):
        return self*(-1)
    def __sub__(self,v):
        return self+(-v)
    def __mul__(self,v):
        v=jet(v)
        return Jet(self.x*v.x,*(self.x*v.d[i]+self.d[i]*v.x for i in range(2)),
                   *(self.x*v.dd[i][j]+self.dd[i][j]*v.x
                     +self.d[i]*v.d[j]+self.d[j]*v.d[i] for i,j in ij))
    __rmul__=__mul__
    def inv(self):
        x,d,h=self.x,self.d,self.dd
        return Jet(1/x,*(-v/x**2 for v in d),
                   *(2*d[i]*d[j]/x**3-h[i][j]/x**2 for i,j in ij))
    def der(self,j):
        return Jet(self.d[j],*self.dd[j])

def jet(v):
    return v if isinstance(v,Jet) else Jet(v)
ij=[(0,0),(0,1),(1,1)]

def trial():
    R=Jet(positive(),1)
    C,D,M,L=positive(),positive(),val(),val()
    G=C*R*R+2*D
    I=R.inv()
    F=C+M*I-D*I*I+L*R*R
    H=C+2*D*I*I
    S=Jet(*(val() for _ in range(6)))
    # Enforce angular setting flux by taking R,Z as derivatives of a potential.
    A=S.der(1)*H.inv()
    B=-S.der(0)*H.inv()
    A=Jet(A.x,*A.d,val(),val(),val())
    B=Jet(B.x,*B.d,val(),val(),val())
    p,t,Fp,Rp=R.x,F.x,F.d[0],A.d[0]
    # A_rr and A_rz fixed by differentiated flux.
    m=2*D/G.x
    l=2*m/p
    lp=(-6*m+4*m*m)/(p*p)
    A=Jet(A.x,*A.d,l*Rp+lp*A.x-B.dd[0][1],l*A.d[1]-B.dd[1][1],A.dd[1][1])
    assert (H*A).d[0]+(H*B).d[1]==0
    assert all((H*A).dd[0][j]+(H*B).dd[1][j]==0 for j in range(2))

    # At amplitude e, diagonal base and only the x shift present.
    # Inverse is quadratic in e. Ricci has degree at most eight.
    rows=[]
    for e in range(5):
        g,d,dd=zero(4,4),zero(4,4,4),zero(4,4,4,4)
        def put(i,j,J):
            g[i][j]=g[j][i]=J.x
            for a in range(2):
                d[a][i][j]=d[a][j][i]=J.d[a]
                for b in range(2):
                    dd[a][b][i][j]=dd[a][b][j][i]=J.dd[a][b]
        put(0,0,-F.inv())
        put(1,1,F)
        put(0,2,-e*F.inv()*A)
        put(1,2,e*F*B)
        put(2,2,R*R+e*e*(-F.inv()*A*A+F*B*B))
        put(3,3,R*R)
        q=zero(4,4)
        q[0][0]=-t+(e*A.x/p)**2
        q[1][1]=1/t+(e*B.x/p)**2
        q[0][1]=q[1][0]=e*e*A.x*B.x/p**2
        q[0][2]=q[2][0]=-e*A.x/p**2
        q[1][2]=q[2][1]=-e*B.x/p**2
        q[2][2]=q[3][3]=1/p**2
        assert all(sum(q[i][s]*g[s][j] for s in range(4))==int(i==j)
                   for i,j in product(range(4),repeat=2))
        # Ricci via curvature of the first kind.
        ix=range(4)
        def low(i,j,k):
            return (d[j][i][k]+d[k][i][j]-d[i][j][k])/2
        up=[[[sum(q[i][s]*low(s,j,k) for s in ix) for k in ix] for j in ix] for i in ix]
        def cur(i,j,k,l):
            return ((dd[j][k][i][l]+dd[i][l][j][k]-dd[i][k][j][l]-dd[j][l][i][k])/2
                   +sum(low(s,i,l)*up[s][j][k]-low(s,i,k)*up[s][j][l] for s in ix))
        def ric(j,l):
            return sum(q[i][k]*cur(i,j,k,l) for i,k in product(ix,repeat=2))
        rows.append([ric(0,2),ric(1,2),ric(2,2)-ric(3,3)])
    # Mixed values odd, diagonal difference even with zero constant.
    odd=[]
    even=Q(0)
    for i in (0,1,2):
        value=Q(0)
        for n in range(1,5):
            z=Q(1,n if i<2 else n*n)
            for j in range(1,5):
                if j!=n:
                    z*=Q(j*j,j*j-n*n)
            value+=z*rows[n][i]
        if i<2: odd.append(value)
        else: even=value

    # Gauge-invariant mixed residual.
    flux=R*R*R*R*((F*B*I*I).der(0)+(F.inv()*A*I*I).der(1))
    lam=3*L-D/p**4
    assert odd[0]+lam*A.x/t==(flux.d[1]-2*H.x*A.x)/(2*p*p*t)
    assert odd[1]-lam*t*B.x==t*(flux.d[0]+2*H.x*B.x)/(2*p*p)
    # Horizontal trace-free projection.
    tf=(even-2*A.x*odd[0]-2*B.x*odd[1]+lam*(-A.x*A.x/t+t*B.x*B.x))
    U=(-A.d[0]+B.d[1]+Fp*A.x/t)/2
    W=(t*B.d[0]-A.d[1]/t)/2
    hess=(3*m*m-5*m)*A.x**2/p**2+(m/p)*(A.x*A.d[0]+B.x*A.d[1])
    assert tf==-2*(U**2-W**2+hess)

for _ in range(10):
    trial()
print("PASS 10 mixed Einstein and horizontal trace-free identities via four-dimensional Ricci")

for _ in range(60):
    C,D,M,L,K=positive(),positive(),val(),val(),positive()
    # Low series coefficients of F/G, F=r^2 f.
    F=[-D,M,C,Q(0),L]
    G=[2*D,Q(0),C,Q(0),Q(0)]
    a=[]
    for j in range(5):
        a.append((F[j]-sum(G[i]*a[j-i] for i in range(1,j+1)))/G[0])
    # (f S'/G)' + (K/(f G)+2/r^4) S = 0.
    # The frequency term is six orders above the indicial term.
    def lead(n):
        return n*(n-3)*a[0]+2
    assert lead(-1)==lead(4)==0
    S={-1:Q(1)}
    for j in range(4):
        S[j]=-sum(i*(j-3)*a[j-i]*S[i] for i in range(-1,j))/lead(j)
    assert [S[j] for j in range(4)]==[-3*M/(4*D),-C/(2*D),Q(0),Q(0)]
    Z=[]
    for j in range(5):
        Z.append((-(j-1)*S[j-1]/2-sum(G[i]*Z[j-i] for i in range(1,j+1)))/G[0])
    assert Z==[1/(4*D),0,0,0,0]
    assert (-D)*5*(-1/D)/2==Q(5,2)
print("PASS 60 indicial and low-series checks")
