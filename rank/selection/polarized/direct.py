#!/usr/bin/env python3
"""Pure Python exact Fourier and Taylor calculation. No inputs or dependencies."""
from fractions import Fraction as Q
from math import gcd
from itertools import product

T = 7  # t degree
H = 6  # h=eta+1 degree
# A monomial has integer key 256*h_degree + 16*t_degree + (k+t_degree)/2.
# Here |k|<=t_degree with the same parity. Products fit each low digit
# before truncation since 2*T < 16. A common denominator keeps sums exact.
class Jet:
    __slots__ = ("p","d")
    def __init__(self, p, d=1):
        self.p = {i:v for i,v in p.items() if v}
        assert d != 0
        if d != 1:
            a = gcd(d,*self.p.values()) * (1 if d>0 else -1)
            if a != 1:
                d //= a
                self.p = {i:v//a for i,v in self.p.items()}
        self.d = d
    def __bool__(self): return bool(self.p)
    def __repr__(self):
        return str({decode(i):str(Q(self.p[i],self.d)) for i in sorted(self.p)})
    def __neg__(self): return Jet({i:-v for i,v in self.p.items()},self.d)
    def __add__(self,r):
        if not isinstance(r,Jet): r=constant(r)
        if not self: return r
        if not r: return self
        x,y=self.d,r.d
        a=gcd(x,y)
        if a>1: x,y=x//a,y//a
        p = {i:v*y for i,v in self.p.items()}
        for i,v in r.p.items(): p[i]=p.get(i,0)+x*v
        return Jet(p,self.d*y)
    __radd__ = __add__
    def __sub__(self,r): return self + (-r)
    def __rsub__(self,r): return r + (-self)
    def __mul__(self,r):
        if not isinstance(r,Jet):
            return Jet({i:v*r.numerator for i,v in self.p.items()},self.d*r.denominator)
        p = {}
        for i,v in self.p.items():
            for j,w in r.p.items():
                k=i+j
                if k < 256*(H+1) and (k&240) <= 16*T:
                    p[k]=p.get(k,0)+v*w
        return Jet(p,self.d*r.d)
    __rmul__ = __mul__
    def __truediv__(self,r): return self * (inverse(r) if isinstance(r,Jet) else Q(1,r))
    def cut(self,n=T,l=H):
        return Jet({i:v for i,v in self.p.items() if i < 256*(l+1) and (i&240)<=16*n},self.d)
    def layer(self,n):
        return Jet({i:v for i,v in self.p.items() if (i&240)==16*n},self.d)
    def time(self,l):
        return Jet({i:v for i,v in self.p.items() if (i>>8)==l},self.d)
    def dt(self):
        return Jet({i-256:(i>>8)*v for i,v in self.p.items() if i>=256},self.d)
    def integrate(self):
        return Jet({i+256:720*v//((i>>8)+1) for i,v in self.p.items() if i<256*H},720*self.d)
    def dz(self): # partial_z / i
        return Jet({i:decode(i)[2]*v for i,v in self.p.items()},self.d)
    def nonzero_primitive(self):
        return Jet({i:420*v//decode(i)[2] for i,v in self.p.items() if decode(i)[2]},420*self.d)
    def reflect(self):
        # Real Laurent coefficients. Conjugation sends k -> -k.
        return Jet({i-decode(i)[2]:v for i,v in self.p.items()},self.d)
    def at(self,n,k,l=0):
        assert abs(k)<=n and (n+k)%2==0
        return Q(self.p.get(256*l+16*n+(n+k)//2,0),self.d)
def decode(i):
    n=(i>>4)&15
    return i>>8,n,2*(i&15)-n
def constant(x): return Jet({0:x.numerator},x.denominator)
zero,one = constant(0),constant(1)
h=Jet({256:1})
tc=Jet({16:1,17:1},2) # t*cos(z)
def inverse(f):
    assert f.p.get(0)==f.d
    x=one-f
    p=one
    for _ in range(T+H): p=one+x*p
    return p
def exp(f):
    assert not f.p.get(0)
    p=one
    for n in range(T+H,0,-1): p=one+f*p/n
    return p
def check(f, n=T,l=H):
    if isinstance(f,Jet):
        r=f.cut(n,l)
        if r: raise AssertionError(r)
    else:
        for x in f: check(x,n,l)

# Matrix functions. Each row of a form lists its three internal components.
I=range(3)
pairs=list(product(I,repeat=2))
def mat(f): return [[f(i,j) for j in I] for i in I]
def diag(x): return mat(lambda i,j:x[i] if i==j else zero)
def scale(c,A): return [[c*v for v in row] for row in A]
def add(A,B): return mat(lambda i,j:A[i][j]+B[i][j])
def sub(A,B): return mat(lambda i,j:A[i][j]-B[i][j])
def tr(A): return sum(A[i][i] for i in I)
def transpose(A): return mat(lambda i,j:A[j][i])
def dot(u,v): return sum(a*b for a,b in zip(u,v))
def cross(u,v):
    return [u[i-2]*v[i-1]-u[i-1]*v[i-2] for i in I]
def cofactor(A): return [cross(A[i-2],A[i-1]) for i in I]
def mul(A,B):
    BT=transpose(B)
    return mat(lambda i,j: dot(A[i],BT[j]))
identity=diag([one]*3)

# Areal gauge. w, v, l are the transverse stretch, lapse log perturbation
# and longitudinal log perturbation. q=partial_eta w. Initial data obey
# a v_z=q w_z, with l(0)=0 in the base run. No supplied longitudinal harmonic is used.
a=inverse(one-h)
def einstein(alternate):
    w,q,v,l=2*tc,-2*tc,-2*tc*tc,zero
    if alternate:
        t2=Jet({33:1})
        t2c2=2*tc*tc-t2
        w+=t2c2
        q+=t2c2/3
        l=2*t2c2
        v=4*t2+(q*w.dz()).nonzero_primitive()
    for m in range(H):
        A=3*a*(exp(2*v)-1)
        B=exp(2*(v-l))
        wp=q
        qp=-(2*a+A)*q-B*(w.dz().dz()+(v-l).dz()*w.dz())
        lp=(A+(one-h)*(q*q-B*w.dz()*w.dz()))/2
        vp=lp-A
        w,q,v,l=[x+xp.time(m).integrate() for x,xp in
                 zip((w,q,v,l),(wp,qp,vp,lp))]
    check(a*v.dz()-q*w.dz())
    # Verify s=cos(h), c=sin(h), p=1-h at fixed delta=pi/2-1.
    s=Jet({0:720,512:-360,1024:30,1536:-1},720)
    c=Jet({256:120,768:-20,1280:1},120)
    check(w.layer(1)-2*tc*(s-(one-h)*c))
    return w,v,l,s,c

# Store A as (A_eta,A_x/i,A_y/i,A_z/i), and two-forms as
# B=(P_yz,P_zx,P_xy), C=(P_eta x,P_eta y,P_eta z)/i.
def geometry(w,v,l):
    n,x,y,m=[a*exp(f) for f in (v,w,-w,l)]
    ni,mi=inverse(n),inverse(m)
    gamma=[[zero,zero,-n.dz()*mi],
           [x.dt()*ni,x.dz()*mi,zero],
           [-y.dz()*mi,y.dt()*ni,zero],
           [zero,zero,m.dt()*ni]]
    sigma=diag([y*m,m*x,x*y]),diag([-n*x,-n*y,-n*m])
    return gamma,sigma,x*y
def zpart(v,j): return v.dz() if j==2 else zero
def curvature(A):
    g,*G=A
    B=[]; C=[]
    for i in I:
        j,k=(i+1)%3,(i+2)%3
        P=cross(G[j],G[k]); Q_=cross(g,G[i])
        B.append([-zpart(G[k][u],j)+zpart(G[j][u],k)-P[u] for u in I])
        C.append([G[i][u].dt()-zpart(g[u],i)+Q_[u] for u in I])
    return B,C
def closure(A,forms):
    g,*G=A
    B,C=forms
    Z=B[2]
    P=[cross(G[j],B[j]) for j in I]
    out=[[Z[u].dz()+sum(P[j][u] for j in I) for u in I]]
    for i in I:
        j,k=(i+1)%3,(i+2)%3
        R=cross(g,B[i]); U=cross(G[j],C[k]); V=cross(G[k],C[j])
        out.append([B[i][u].dt()+R[u]+zpart(C[k][u],j)-zpart(C[j][u],k)
                    +U[u]-V[u] for u in I])
    return out
def blocks(F,sigma):
    B,C=F; E,D=sigma
    # First matrix is N^T when second (twice the opposite block) vanishes.
    M=mul(diag([inverse(E[i][i]) for i in I]),B)
    opp=add(M,mul(diag([inverse(-D[i][i]) for i in I]),C))
    return M,opp
def check_curvature(F,sigma,n,l):
    M,opp=blocks(F,sigma)
    check(sub(M,transpose(M)),n,l)
    check(tr(M)+3,n,l)
    check(opp,n,l)
def wedge(F):
    B,C=F
    X=mul(transpose(B),C)
    return scale(-((one-h)*(one-h)*(one-h)*(one-h))/2,add(X,transpose(X)))

# Frechet derivative. The Einstein part uses cyclicity of trace to
# differentiate tr sqrt, summing one more power than the root itself.
# Other terms differentiate the actual determinant and its trace prefactor.
def action(X,depth):
    X=mat(lambda i,j:X[i][j].cut(T,depth))
    tau=tr(X)
    z=inverse(tau/3)
    U=sub(scale(z,X),identity)
    Cof=cofactor(U)
    det=dot(U[0],Cof[0])
    XX=sub(X,identity)
    check(XX,0)
    power=identity
    root=identity
    gradtrace=scale(0,identity)
    c=Q(1)
    for j in range(1,T+2):
        c *= (Q(3,2)-j)/j
        gradtrace=add(gradtrace,scale(c*j,power))
        power=mul(power,XX)
        root=add(root,scale(c,power))
    check(sub(mul(root,root),X),T,depth)
    check(sub(scale(2,mul(root,gradtrace)),identity),T,depth)
    ein= sub(scale(2,identity),scale(4*tr(root)/3,gradtrace))
    # dD = cofactor(U) : ( z dX - z^2 X tr(dX)/3 ).
    cofx=sum(Cof[i][j]*X[i][j] for i,j in pairs)
    dD=sub(scale(z,Cof),scale(z*z*cofx/3,identity))
    mod=add(scale(det*det,identity),scale(2*tau*det,dD))
    grad=add(ein,mod)
    R=scale(inverse(tr(root)/3),root)
    response=mul(sub(identity,scale(Q(1,2),grad)),R)
    return grad,response,U,det,R,root

def dual_test(X,grad,depth):
    # Independent dual number check of the density along symmetric directions.
    X=mat(lambda i,j:X[i][j].cut(T,depth))
    tau=tr(X)
    inv=inverse(tau/3)
    U=sub(scale(inv,X),identity)
    Z=sub(X,identity)
    for a0,b0 in pairs:
        if b0<a0: continue
        dX=mat(lambda i,j:one if {i,j}=={a0,b0} else zero)
        dtau=tr(dX)
        dU=scale(inv,sub(dX,scale(dtau*inv/3,X)))
        D,dD=zero,zero
        for k in I:
            for e in (-1,1):
                A,B,C=[(k+e*i)%3 for i in I]
                D+=e*U[0][A]*U[1][B]*U[2][C]
                dD+=e*(dU[0][A]*U[1][B]*U[2][C]+U[0][A]*dU[1][B]*U[2][C]
                       +U[0][A]*U[1][B]*dU[2][C])
        P,dP=identity,scale(0,identity)
        c=Q(1)
        f,df=constant(3),zero
        for j in range(1,T+2):
            P,dP=mul(P,Z),add(mul(dP,Z),mul(P,dX))
            c *= (Q(3,2)-j)/j
            f+=c*tr(P)
            df+=c*tr(dP)
        check(2*dtau-4*f*df/3+dtau*D*D+2*tau*D*dD-tr(mul(grad,dX)),T,depth)

def apply(M,forms): return tuple(mul(b,transpose(M)) for b in forms)
def join(A,B): return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]
def flat(A): return sum(A,[])
def split(v): return [v[j:j+3] for j in range(0,12,3)]
def coefficient(A,n,l): return [[x.layer(n).time(l) for x in row] for row in A]
def closure_inverse():
    # Columns of alpha -> [alpha]_cross wedge Sigma at t=h=0.
    columns=[]
    for i in range(12):
        u=[zero]*12
        u[i]=one
        columns.append([x.at(0,0) for x in flat(closure(split(u),(identity,scale(-1,identity))))])
    rows=[list(v)+[Q(i==j) for j in range(12)] for i,v in enumerate(zip(*columns))]
    for i in range(12):
        j=next(n for n in range(i,12) if rows[n][i])
        rows[i],rows[j]=rows[j],rows[i]
        d=rows[i][i]
        rows[i]=[x/d for x in rows[i]]
        for j in range(12):
            if j==i: continue
            c=rows[j][i]
            rows[j]=[x-c*y for x,y in zip(rows[j],rows[i])]
    return [r[12:] for r in rows]

def solve_connection(Gamma,sigma,response):
    P=apply(response,sigma)
    A=Gamma
    inv=closure_inverse()
    alpha=split([zero]*12)
    # Triangular by t, then h. No derivative of A occurs in closure.
    check(closure(A,P),5,3)
    for n in (6,7):
        for l0 in range(4):
            v=flat(coefficient(closure(A,P),n,l0))
            delta=split([-dot(r,v) for r in inv])
            alpha=join(alpha,delta)
            A=join(A,delta)
    check(closure(A,P),7,3)
    return alpha

def solve_metric(Gamma,sigma,alpha):
    # Use independent curvature constraints to solve for lapse v6 and
    # longitudinal log stretch l6. They enter (tr M, opp_xx, M12-M21)
    # by (6v6-2l6'/a, -(l6'+v6')/a, -2 Dz(v6)/a).
    M,O=blocks(curvature(join(Gamma,alpha)),sigma)
    rho=tr(M).layer(6)
    psi=O[0][0].layer(6)
    v6=(a*(M[0][1]-M[1][0])/2).layer(6).time(0).nonzero_primitive()
    l6=zero
    for j in range(4):
        lp=a*(3*v6+rho/2)
        vp=a*psi-lp
        v6+=vp.time(j).integrate()
        l6+=lp.time(j).integrate()
    return v6,l6


def reality(F):
    # (F_i wedge conj(F_j))/(2i nu_0). Conjugating the electric
    # coefficient i C sends i -> -i, in addition to k -> -k.
    B,C=F
    E=mul(transpose(C),mat(lambda i,j:B[i][j].reflect()))
    M=mul(transpose(B),mat(lambda i,j:C[i][j].reflect()))
    p2=(one-h)*(one-h)
    return scale(p2*p2/2,sub(E,M))

def run(alternate):
    print("Alternate data" if alternate else "Base data")
    w,v,l,s,c=einstein(alternate)
    gamma,sigma,xy=geometry(w,v,l)
    reference=curvature(gamma)
    check(closure(gamma,sigma),T,H-1)
    check(closure(gamma,reference),T,H-2)
    check_curvature(reference,sigma,T,H-2)
    print('Einstein check through t^7 h^4 passed')

    X=wedge(reference)
    grad,W,U,D,R,root=action(X,4)
    dual_test(X,grad,4)
    check(sub(W,identity),5,4)
    check(sub(R,scale(-1,transpose(blocks(reference,sigma)[0]))),7,4)
    p3=(one-h)*(one-h)*(one-h)
    check(U[0][0].layer(1)-4*p3*c*tc,1,4)
    check(U[1][1].layer(1)+4*p3*c*tc,1,4)
    check(U[0][1].layer(1)+4*p3*s*tc.dz(),1,4)
    check(D,3,4)
    print('Gradient check for all 6 symmetric directions through t^7 h^4 passed')
    print('Y_33[+2], det U_4[+4], W_6,xx[+6] =',U[2][2].at(2,2),D.at(4,4),W[0][0].at(6,6))
    alpha=solve_connection(gamma,sigma,W)
    print('12-component closure solve through t^7 h^3 passed')
    for n in (6,7):
        print('alpha at +%d'%n,[[str(x.at(n,n)) for x in r] for r in alpha])

    v6,l6=solve_metric(gamma,sigma,alpha)
    print("v6, v6', l6' at +6 =",v6.at(6,6),v6.dt().at(6,6),l6.dt().at(6,6))
    gfix,sfix,xyfix=geometry(w,v+v6,l+l6)
    A=join(gfix,alpha)
    F=curvature(A)
    check(closure(gfix,sfix),7,3)
    check(closure(A,F),7,2)
    check_curvature(F,sfix,6,2)
    Xfix=wedge(F)
    gradfix,Wfix,Ufix,Dfix,Rfix,rootfix=action(Xfix,2)
    dual_test(Xfix,gradfix,2)
    check(sub(Wfix,W),7,2)
    check(closure(A,apply(Wfix,sfix)),7,1)
    check(closure(A,apply(gradfix,F)),6,1)
    for b,d in zip(F,apply(scale(-1,Rfix),sfix)): check(sub(b,d),6,2)
    print('Repaired curvature, direct stationarity, and corrected closure passed')
    M,O=blocks(F,sfix)
    Ge,GO=blocks(curvature(gfix),sfix)
    LC=xyfix*(GO[0][1]+GO[1][0])/2
    check(LC,7,2)
    raw=xyfix*(O[0][1]+O[1][0])/2
    positive,negative=raw.at(7,7),raw.at(7,-7)
    print('Symmetric xy [+7], [-7] =',positive,negative)
    print('Imaginary part, [+7] divided by i =',(negative-positive)/2)

    for real_field in (w,v,l,v6,l6):
        check(real_field-real_field.reflect())
    Z=reality(F)
    check(Z,6,2)
    rz=(Z[0][1]+Z[1][0])/2
    # At order seven, F_0=-Sigma_0, and the first opposite-chirality
    # residual is at t^7. The coordinate xy entry has scale factor a^2.
    check(xyfix*rz-(raw.reflect()-raw)/2,7,2)
    print('Direct symmetric mixed wedge / (2i nu_0) at +7 =',rz.at(7,7))
    print('Lower harmonic control, +5 =',rz.at(7,5))
    # Post-solve check via Cayley-Hamilton. Its result never enters the solve.
    # The dropped trace term (5/2)D^2 R starts at amplitude degree eight.
    for shape,determinant,response,scale_matrix,level in (
        (U,D,W,R,4), (Ufix,Dfix,Wfix,Rfix,2)
    ):
        square=mul(shape,shape)
        dev=sub(square,scale(tr(square)/3,identity))
        expected=sub(identity,scale(3*determinant,mul(dev,scale_matrix)))
        check(determinant,3,level)
        check(sub(response,expected),7,level)
    print("Post-solve determinant-gradient identity passed for both curvatures")
    return rz.at(7,7),rz.at(7,5)

if __name__=='__main__':
    top,low=run(False)
    top2,low2=run(True)
    if not (top and top==top2 and low!=low2):
        raise AssertionError('Failed comparison between data sets')
    print('Both projections agree. The lower harmonic changes and the top survives.')
