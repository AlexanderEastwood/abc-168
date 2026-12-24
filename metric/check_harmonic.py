"""Exact Ricci coefficient tests and rational recurrences for the doubled mode."""
from fractions import Fraction as Q
from pathlib import Path
from random import Random
from itertools import product
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_beam import curvature, zero

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

# Arithmetic in the order-two truncated polynomial ring.
class Jet(tuple):
    def __new__(cls,a=0,b=0,c=0):
        return tuple.__new__(cls,(Q(a),Q(b),Q(c)))
    def __neg__(self):
        return Jet(*(-x for x in self))
    def __add__(self,b):
        b=asjet(b)
        return Jet(*(x+y for x,y in zip(self,b)))
    __radd__=__add__
    def __sub__(self,b):
        return self+(-b)
    def __rsub__(self,b):
        return b+(-self)
    def __mul__(self,b):
        b=asjet(b)
        return Jet(*(sum(self[i]*b[m-i] for i in range(m+1)) for m in range(3)))
    __rmul__=__mul__
    def __truediv__(self,b):
        u,v,w=asjet(b)
        return self*Jet(1/u,-v/u**2,v*v/u**3-w/u**2)
    def __rtruediv__(self,b):
        return asjet(b)/self
    def __bool__(self):
        return any(self)

def asjet(x):
    return x if isinstance(x,Jet) else Jet(x)

rng=Random(197)
def random_jet():
    return Jet(*(Q(rng.randint(-7,7),11) for _ in range(3)))

def test(r,C,D,M,L,q):
    # Replace ik by rational q to check polynomial identities directly.
    # R carries radial Taylor coefficients, e carries the mode amplitude.
    R=Jet(r,1)
    f=C+M/R-D/(R*R)+L*R*R
    assert f[0]
    n,b,u,h=(random_jet() for _ in range(4))
    g,dg,ddg=zero(4,4),zero(4,4,4),zero(4,4,4,4)
    def install(i,j,a=0,e=0,ee=0):
        col=[asjet(a),asjet(e),asjet(ee)]
        def value(m,k):
            return Jet(*((2 if m==2 else 1)*v[m]*(q*l)**k for l,v in enumerate(col)))
        for i,j in ((i,j),(j,i)):
            g[i][j]=value(0,0)
            dg[0][i][j]=value(1,0)
            dg[2][i][j]=value(0,1)
            ddg[0][0][i][j]=value(2,0)
            ddg[2][0][i][j]=ddg[0][2][i][j]=value(1,1)
            ddg[2][2][i][j]=value(0,2)
    install(0,0,-1/f,ee=-2*n/f)
    install(1,1,f,ee=2*b*f)
    install(1,3,e=f*h)
    install(2,2,R*R,ee=2*R*R*u)
    install(3,3,R*R,ee=2*R*R*u+f*h*h)
    import check_beam
    old=check_beam.Q
    try:
        check_beam.Q=lambda x: x if isinstance(x,Jet) else Q(x)
        ric,_=curvature(g,dg,ddg)
    finally:
        check_beam.Q=old
    P2=Jet(r*r,0,2*r*r*u[0])
    lam=3*L-D/(P2*P2)
    out=[[asjet(ric[i][j])-lam*g[i][j]-(C+2*D/P2)*(i==j>=2)
          for j in range(4)] for i in range(4)]
    k=-q*q
    t=n+b
    F,Fp,_=f
    odd=F*Fp*h[1]+F*F*h[2]+k*F*h[0]/(2*r*r)
    for i,j in product(range(4),repeat=2):
        assert out[i][j][0]==0
        assert out[i][j][1]==odd*({i,j}=={1,3})
    assert out[2][2][2]-out[3][3][2]+2*h[0]*odd==4*k*t[0]-F*F*h[1]**2/2
    assert out[0][2][2]/(2*q)==n[1]+Fp*(n[0]-t[0]/2)/F-t[1]-u[1]+t[0]/r-F*h[0]*h[1]/(4*r*r)
    assert out[2][2][2]==((2*C+4*D/r**2+4*k)*u[0]+4*k*t[0]-2*(F+r*Fp)*n[0]
        -2*r*F*n[1]+r*F*t[1]+r*(4*F+r*Fp)*u[1]+2*r*r*F*u[2]+F*k*h[0]**2/(2*r*r))

for i in range(1,7):
    test(Q(i+2,5),Q(3,2),Q(5,4),Q(i-3,8),Q(i-4,2),Q(i+3,2))
print("PASS 6 exact four-dimensional second-order Ricci expansions with arbitrary radial jets")

# Sparse Laurent polynomials in (r, M, L, K) truncated in positive r degree.
# Only r^0,...,r^12 matter after multiplying the residual by r^5.
class Poly(dict):
    def __add__(self,b):
        d=Poly(self)
        for x,a in poly(b).items():
            d[x]=d.get(x,0)+a
            if d[x]==0:
                del d[x]
        return d
    __radd__=__add__
    def __neg__(self):
        return Poly({x:-a for x,a in self.items()})
    def __sub__(self,b):
        return self+(-b)
    def __rsub__(self,b):
        return b+(-self)
    def __mul__(self,b):
        d=Poly()
        for x,a in self.items():
            for y,c in poly(b).items():
                if x[0]+y[0]>14:
                    continue
                z=tuple(i+j for i,j in zip(x,y))
                d[z]=d.get(z,0)+a*c
        return Poly({x:a for x,a in d.items() if a})
    __rmul__=__mul__
    def __truediv__(self,b):
        return self*Q(1,b)
    def coeff(self,i):
        return Poly({(0,)+x[1:]:a for x,a in self.items() if x[0]==i})

def poly(x):
    return x if isinstance(x,Poly) else (Poly({(0,0,0,0):Q(x)}) if x else Poly())

def term(i=0,m=0,l=0,k=0):
    return Poly({(i,m,l,k):Q(1)})

def E(x,n=0):
    return Poly({y:a*(y[0]-n) for y,a in x.items() if y[0]!=n})

def check_series(special,leading):
    if special:
        m,k,ki=Poly(),Q(57,14),Q(14,57)
    else:
        m,k,ki=term(m=1),term(k=1),term(k=-1)
    L=term(l=1)
    F=-1+m*term(1)+term(2)+L*term(4)
    h=term(leading)
    def j(h):
        return term(-2)*F*F*E(h)
    for i in range(leading+1,12 if special else (3 if leading==0 else 8)):
        h-=term(i)*(E(j(h),3)+k*F*h).coeff(i-2)/(i*(i-5))
    T=ki*term(-4)*F*F*E(h)*E(h)/8
    U=T*(2+term(2))/4
    N=(((2+4*k)*term(2)+4)*U+(4*k*term(2)+4*F-E(F))*T+E(F)*E(U,2)
       +F*E(E(U,2),3)-F*E(T,2)-j(h)*h/2+F*k*h*h/2)/2
    out=E(N,4)-F*E(T+U,2)-(E(F)/2-2*F)*T-h*j(h)/4
    if leading==0:
        assert out.coeff(0)==7*k/8
    elif special:
        assert all(not out.coeff(i) for i in range(10))
        assert out.coeff(10)==-(7700*L+3657)/114
        assert out.coeff(12)==-(36509900*L+13874367)/89376
        assert 7700*13874367!=36509900*3657
    else:
        assert all(not out.coeff(i) for i in range(7))
        assert out.coeff(7)==-25*m*ki/2
        assert out.coeff(8)==25*(-57+14*k-30*m*m)*ki/16

check_series(False,0)
check_series(False,5)
check_series(True,5)
print("PASS exact residual coefficients in both local solutions, including the exceptional parameters")

# Verify the radial elimination directly with arbitrary values of h,
# its first derivative and the coefficient derivatives t',u',u''.
for r,mu,ell in product((Q(1,2),Q(5,4),Q(2)),(Q(-3),Q(0),Q(4)),(Q(-1),Q(0),Q(2))):
    k=Q(9,5)
    f=1+mu/r-1/r**2+ell*r*r
    fp=-mu/r**2+2/r**3+2*ell*r
    h,hp,t,tp,u,up,upp,n,np=[Q(rng.randrange(-6,7),7) for _ in range(9)]
    mix=(f*np+fp*n-f*(tp+up)-(fp/2-f/r)*t-f*f*h*hp/(4*r*r))
    xx=((2+4/r**2+4*k)*u+4*k*t-2*(f+r*fp)*n-2*r*f*np+
        r*f*tp+r*(4*f+r*fp)*up+r*r*f*upp+f*k*h*h/(2*r*r))
    F,EF=r*r*f,2*r*r*f+r**3*fp
    T,U=r*r*t,r*r*u
    E2T,E2U,E32U=r**3*tp,r**3*up,r**4*upp
    N=r**4*f*n
    E4N=r**5*(f*np+fp*n)
    J=r**3*f*f*hp
    assert E4N-F*(E2T+E2U)-(EF/2-2*F)*T-h*J/4==r**5*mix
    rhs=((4+(2+4*k)*r*r)*U+(4*k*r*r+4*F-EF)*T+EF*E2U
         +F*E32U-F*E2T-J*h/2+F*k*h*h/2)
    assert rhs-2*N == r**4*xx+2*r**5*mix
print("PASS 27 independent radial elimination checks")
