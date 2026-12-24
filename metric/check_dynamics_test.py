"""Exact local tests for dynamics_test.md. Run without -O."""
from fractions import Fraction as F
from itertools import permutations

if not __debug__:
    raise RuntimeError("Assertions required")


def momentum(k):
    """Contributions with only direction 1 differentiated."""
    return [-k[1][1]-k[2][2], k[0][1], k[0][2]]


for i, (a,b) in enumerate(((1,1),(0,1),(0,2))):
    dk = [[0]*3 for j in range(3)]
    dk[a][b] = dk[b][a] = 1
    dk[0][0] = 17  # algebraic change cancels
    assert momentum(dk) == [int(j==i)*(-1 if i==0 else 1) for j in range(3)]

# Spatial diagonal Hessian reads one X derivative at a time, including
# normal-velocity slots supplied as independent spatial functions.
for dim in (4,36):
    slots=set()
    for col in range(4):
        i = col or 1
        j = i%3+1
        for a in range(dim):
            jet=(a,tuple(sorted((i,i,col))))
            row=[int(jet==(d,tuple(sorted((i,i,h))))) -
                 int(jet==(d,tuple(sorted((j,j,h)))))
                 for d in range(dim) for h in range(4)]
            assert sum(abs(x) for x in row)==1 and row[4*a+col]==1
            slots.add((a,col))
    assert len(slots)==4*dim
    print("Target dimension",dim,"independent derivative slots",len(slots))

# A determinant-density depending on four vectors vanishes on repeats
# and changes sign under odd permutations.
def determinant(cols):
    d=0
    for p in permutations(range(4)):
        a=(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
        for i in range(4):
            a*=cols[i][p[i]]
        d+=a
    return d


cols=[[int(i==j)+i*(j+1) for i in range(4)] for j in range(4)]
d=determinant(cols)
assert d
for i,j in permutations(range(4),2):
    a=cols[:]
    a[i]=[x-7*y for x,y in zip(a[i],a[j])]
    assert determinant(a)==d
    a[i]=a[j]
    assert determinant(a)==0


# Ordinary coefficients of series in tilde proper time u.
N=10


class Jet:
    def __init__(self,x):
        self.a=[F(x)]+[F(0)]*N

    @staticmethod
    def of(values):
        out=Jet(0)
        out.a=list(values)
        assert len(out.a)==N+1
        return out

    def __add__(self,other):
        return Jet.of(x+y for x,y in zip(self.a,jet(other).a))

    __radd__=__add__

    def __neg__(self):
        return Jet.of(-x for x in self.a)

    def __sub__(self,other):
        return self+(-other)

    def __rsub__(self,other):
        return -self+other

    def __mul__(self,other):
        b=jet(other).a
        return Jet.of(sum(self.a[j]*b[i-j] for j in range(i+1)) for i in range(N+1))

    __rmul__=__mul__

    def D(self):
        return Jet.of([i*self.a[i] for i in range(1,N+1)]+[F(0)])

    def integral(self):
        return Jet.of([F(0)]+[self.a[i]/(i+1) for i in range(N)])

    def exp(self):
        assert self.a[0]==0
        y=Jet(1)
        for i in range(1,N+1):
            y.a[i]=sum(j*self.a[j]*y.a[i-j] for j in range(1,i+1))/i
        return y

    def check(self,n=N):
        assert not any(self.a[:n+1]),self.a[:n+1]


def jet(x):
    return x if isinstance(x,Jet) else Jet(x)


def gravity(C,D,m2,a,b0,nu=0):
    """Exact Taylor recursion. V=2 Lambda + 3 m^2 xi^2/2 + nu xi^6."""
    lam=-C-D
    K=C+2*D
    J=4*lam+3*m2
    assert J>0 and a*a==b0*b0
    # Log scale factors are L and M.
    L,M,H,B,x,p=map(Jet,(0,0,b0/2,b0/2,0,a))
    for n in range(N+1):
        theta=2*H+B
        w=(-2*L).exp()
        x2=x*x
        x4=x2*x2
        V=2*lam+F(3,2)*m2*x2+nu*x4*x2
        Vx=3*m2*x+6*nu*x4*x
        angular=C*w+D*w*w
        rhs=(H,B,F(1,2)*V+angular-theta*H,
             F(1,2)*V-D*w*w-theta*B,p,-theta*p-F(1,3)*Vx)
        if n<N:
            for y,f in zip((L,M,H,B,x,p),rhs):
                y.a[n+1]=f.a[n]/(n+1)
    # Tilde metric equations and energy constraint
    (H*H+2*H*B-F(1,2)*V-angular-F(3,4)*p*p).check()
    (-theta.D()-2*H*H-B*B-F(3,2)*p*p+F(1,2)*V-D*w*w).check(N-1)
    # Clock metric and physical time derivative
    phi=x.exp()
    scale=(F(1,2)*x).exp()
    def dot(y):
        return scale*y.D()
    h=scale*(H-F(1,2)*p)
    k=scale*(B-F(1,2)*p)
    area=phi*w  # inverse physical squared angular scale
    R=2*dot(2*h+k)+(2*h+k)*(2*h+k)+2*h*h+k*k
    (R-2*C*area-phi*(2*V+Vx)).check(N-1)
    ((h-k)*dot(phi)+(dot(h-k)+(2*h+k)*(h-k)-C*area)*phi-
     2*D*area*area).check(N-1)
    # Reconstruct phi recursively from anisotropy alone. The coefficient
    # of the nth unknown is 2D+nK because h-k vanishes at launch.
    s=(h-k)*scale
    t=dot(h-k)+(2*h+k)*(h-k)-C*area
    rhs=2*D*area*area
    assert s.a[0]==0 and s.a[1]==K and t.a[0]==2*D
    found=Jet(0)
    for n in range(N):
        known=sum((t.a[n-j]+j*s.a[n-j+1])*found.a[j] for j in range(n))
        found.a[n]=(rhs.a[n]-known)/(2*D+n*K)
    (found-phi).check(N-1)
    Z=R-2*C*area
    law=phi*Z-phi*phi*V
    (law.D()-found*Z.D()).check(N-2)
    assert Z.a[0]==4*lam and law.a[0]==2*lam
    if b0==a:
        assert h.a[0]==k.a[0]==dot(h).a[0]==0
        assert dot(k).a[0]==-K
        assert R.a[0]==-2*K and dot(R).a[0]==J*a
    return L,M,x,(-F(1,2)*x).exp().integral(),R


cases=0
for C,D,m2 in [(F(1,4),F(1,8),F(2)),(F(2),F(3),F(9))]:
    for a in map(F,(1,2,-1)):
        L,M,x,t,R=gravity(C,D,m2,a,a)
        Ll,Mm,y,t2,R2=gravity(C,D,m2,-a,a)
        (Ll-L).check()
        (Mm-M).check()
        (y+x).check()
        assert t.a[1]==t2.a[1] and t.a[2]!=t2.a[2]
        nu=F(2,5)
        Ln,Mn,xn,tn,Rn=gravity(C,D,m2,a,a,nu)
        (Ln-L).check(7)
        (Mn-M).check(7)
        (xn-x).check(6)
        assert (xn-x).a[7]==-nu*a**5/21
        (tn-t).check(7)
        (Rn-R).check(4)
        assert (Rn-R).a[5]==6*nu*a**5
        cases+=3
print("Exact tilde constraints, physical Ricci and shear through degree",N-1,
      "for",cases,"solutions")
print("Passed scalar reconstruction, curvature matching, reflection and sixth-order potential tests")

# Section 8. Check the Schur complement against explicit elimination
# for G(E,x)=E^p A(x), A(x)=1+x^2. At fixed phi the eliminated term
# G+(1-phi)E is a constant times A(x)^(-1/(p-1)).
cases=0
for order in range(2,13):
    alpha=-F(1,order-1)
    for x in [F(0),F(1,3),F(-2),F(5,7)]:
        A0,Ax,Axx=1+x*x,2*x,2
        for E in (F(1,10),F(-1,20)):
            Gxx=Axx*E**order
            Gxe=order*Ax*E**(order-1)
            Gee=order*(order-1)*A0*E**(order-2)
            schur=Gxx-Gxe*Gxe/Gee
            value=(1-order)*A0*E**order
            actual=value*(alpha*Axx/A0+alpha*(alpha-1)*(Ax/A0)**2)
            assert schur==actual
            assert schur/E**order==Axx-F(order,order-1)*Ax**2/A0
            cases+=1
print("Legendre Hessian at fixed auxiliary scalar:",cases,"exact comparisons")

# Section 9. Solve the Hamiltonian constraint and symmetrize the
# momentum symbol at exact sample data, including nonzero v.
checked=0
for U in map(F,(-3,0,1,10)):
    for v1 in map(F,(-3,0,2)):
        for v2 in map(F,(-1,0,2)):
            S=F(14)
            vv=v1*v1+v2*v2
            K11=(U+vv)/S-S/4
            assert (K11+S)**2-(K11*K11+S*S/2+2*vv)==2*U
            a=F(1,4)-(U+vv)/S**2
            assert a>0
            x,y=2*v1/S,2*v2/S
            H=[[a,x,y],[x,1+x*x/a,x*y/a],[y,x*y/a,1+y*y/a]]
            for i,j in ((1,0),(0,1),(-2,3)):
                M=[[0,i,j],[a*i,i*x,i*y],[a*j,j*x,j*y]]
                P=[[sum(u*v for u,v in zip(row,col))
                    for col in zip(*M)] for row in H]
                assert P==list(map(list,zip(*P)))
                checked+=1
print("Smooth constraints and positive symmetrizer:",checked,"exact symbols")

# Section 10. Hook up the interior representatives and free expansion.
from itertools import product
count=0
for u1,u2,u3,b in product(range(6),repeat=4):
    T=u1+u2+u3-b
    I=T*T-b*b-u1*u1-u2*u2-u3*u3
    assert 3*I<=2*max(T,0)**2
    if u1==u2==u3 and b*u1>0:
        assert I==6*u1*(T-2*u1)
        assert 6*(T-4*u1)<0
        assert 3*I<2*max(T,0)**2
        for phi in (F(1,2),F(4,3)):
            inv_radius_sq=u1/phi
            for rhs in map(F,(-4,0,7)):
                H3=(rhs-3*inv_radius_sq-1)/2
                assert 3*inv_radius_sq+1+2*H3==rhs
                count+=1
print("Hopf scalar range and adjustable expansion constraints:",count,"tests")
