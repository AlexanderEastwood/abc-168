"""Checks for the transversely averaged Schouten xy row, SymPy only.

No other program imported. Greek coordinate order eta,x,y,z. Internal rows.
At relative degree zero and one divide the shape source by t^r, r>=2.
"""
import sympy as s
from itertools import combinations, product
i=s.I
eta=(-1,1,1,1)
M=s.Matrix
ind=range(4)
E=[(0,j) for j in (1,2,3)]
B=[(2,3),(3,1),(1,2)]
pairs=E+B
def zero(a):
    if isinstance(a,s.MatrixBase):
        for x in a: zero(x)
        return
    assert s.expand(a)==0,s.expand(a)
def chiral(A):
    return M([-i*A[P]-A[Q] for P,Q in zip(E,B)])
def matrix(i,j):
    m=s.zeros(4)
    m[i,j]=1
    m[j,i]=-1
    return m
def check_chirality():
    g=s.diag(*eta)
    for L,K in product([matrix(*P) for P in pairs],repeat=2):
        zero(chiral(L*g*K-K*g*L)-chiral(L).cross(chiral(K)))
    # The connection projection preserves the bracket and hence curvature.
    # Real coframes deformed by any scalar h into gamma-orthonormal coframes.
    h=s.Symbol("h", nonzero=True)
    U=M(6,6,lambda a,b:s.Symbol("R%d%d"%(min(a,b),max(a,b))))
    T=[matrix(*P) for P in pairs]
    def R(a,b,c,d):
        return sum(A[a,b]*K[c,d]*U[j,l] for j,A in enumerate(T) for l,K in enumerate(T))
    S=M(4,4,lambda a,b:sum(eta[l]*R(l,a,l,b) for l in ind))
    F=M.hstack(*[chiral(M(4,4,lambda a,b:R(a,b,*P))) for P in pairs])
    beta=(F[:,3:]-i*F[:,:3])/2
    for a,b in combinations(range(3),2):
        # R above is in gamma coframe. In g coframe curvature coefficients
        # gain h^2, as does the covariant Schouten in an off-diagonal row.
        zero(h**2*S[a+1,b+1]/2-(h**2*beta[a,b]+h**2*beta[b,a])/2)
    print("Lorentz projection bracket and Schouten off-diagonals agree for all pair-symmetric tensors.")
# Symmetry and trace-free hypotheses required by the explicit inverse.
sigmas=[-i*matrix(*P)+matrix(*Q) for P,Q in zip(E,B)]
def inverse(D):
    return [sum((eta[m]*D[m]*M([S[l,m] for S in sigmas]) for m in ind),s.zeros(3,1)) for l in ind]
def wedge_check(D,alpha):
    for a,b,c in combinations(ind,3):
        v=s.zeros(3,1)
        for m,j,l in [(a,b,c),(b,c,a),(c,a,b)]:
            S=M([W[j,l] for W in sigmas])
            v+=alpha[m].cross(S)+D[m]*S
        zero(v)
def arbitrary():
    D=[]
    for m in ind:
        a,b,c,d,e=s.symbols("d%d_0:5"%m)
        D.append(M([[a,b,c],[b,d,e],[c,e,-a-d]]))
    wedge_check(D,inverse(D))
    # Scalar operators α × Σ as 3-vector, 3-form rows.
    h=s.symbols("h:12")
    trial=[M(h[3*m:3*m+3]) for m in ind]
    V=[]
    for a,b,c in combinations(ind,3):
        out=s.zeros(3,1)
        for m,j,l in [(a,b,c),(b,c,a),(c,a,b)]:
            out+=trial[m].cross(M([S[j,l] for S in sigmas]))
        V.extend(out)
    determinant=M(V).jacobian(h).det()
    assert determinant!=0
    print("The explicit inverse solves all 12 closure rows for 20 arbitrary STF derivatives. Determinant",determinant)
if __name__=="__main__":
    check_chirality()
    arbitrary()
p,z,t=s.symbols("p z t",real=True)
def lin(q):
    if isinstance(q,s.MatrixBase):return q.applyfunc(lin)
    q=s.expand(q)
    return q.coeff(t,0)+t*q.coeff(t,1)
def partial(j,f):
    return -f.diff(p) if j==0 else f.diff(z) if j==3 else f*0
def test():
    a=1/p
    # b,f,g and all nuisance functions may have arbitrary complex coefficients.
    b,c,f,g,d,e,u=[s.Function(j)(p,z) for j in "bcfgdeu"]
    P=s.diag(1,-1,0)
    Z=s.diag(1,1,-2)
    T=b*Z+t*(c*Z+f*P+M([[0,i*g,d],[i*g,0,e],[d,e,0]]))
    # Keep a potential order-one spatially uniform phase in the closure as a check.
    chi=s.Function("chi")(p)
    h=[a*(1+t*(u0+i*chi/2)) for u0 in (0,u,-u,0)]
    inv=[lin(2*p-p*p*w) for w in h]
    for w,m in zip(h,inv):zero(lin(w*m)-1)
    # Cartan connection in a diagonal coframe h_A dx^A, lower both Lorentz indices.
    def omega(l):
        return M(4,4,lambda j,k:lin(
            eta[j]*int(j==l)*partial(k,h[j])*inv[k] -
            eta[k]*int(k==l)*partial(j,h[k])*inv[j]))
    A=[chiral(omega(l)) for l in ind]
    Gamma=[v.hat() for v in A]
    # Frame covariant derivative on a two-index internal tensor.
    D=[lin(inv[j]*(partial(j,T)+Gamma[j]*T-T*Gamma[j])) for j in ind]
    alpha=inverse(D)
    wedge_check(D,alpha)
    alpha=[lin(h[j]*v) for j,v in enumerate(alpha)]
    def curvature(j,k):
        return lin(partial(j,alpha[k])-partial(k,alpha[j])+
                   Gamma[j]*alpha[k]-Gamma[k]*alpha[j])
    # Convert to the opposite block of the gamma coframe.
    Q=M.hstack(*[lin(inv[j]*inv[k]*curvature(j,k)) for j,k in pairs])
    beta=lin((Q[:,3:]-i*Q[:,:3])/2)
    # Convert the symmetrized xy row to coordinates, retaining the gamma factors.
    twice=lin(h[1]*h[2]*(beta[0,1]+beta[1,0]))
    target=6*(-b.diff(z)*u.diff(p)+b.diff(p)*u.diff(z)-2*a*b*u.diff(z))
    target+=-g.diff(p,2)-g.diff(z,2)+2*f.diff(p,z)-4*a*(f.diff(z)-g.diff(p))-6*a*a*g
    zero(twice-i*t*target)
    print("All complex source terms and the frame factors reproduce 2 sym Delta-beta in xy = i O at relative order one.")
    print("Axial, both spin-one sources and an extra time-only first phase contribute zero to this row.")
if __name__=="__main__":
    test()
def fourier():
    q,k=s.symbols("q k",real=True)
    R,I=s.symbols("R I",real=True)
    b0=s.Function('b0',real=True)(p)
    a=1/p
    Z=s.diag(1,1,-2)
    T=b0*Z
    A=[s.zeros(3,1)]+[i*a*s.eye(3)[:,j] for j in range(3)]
    Gamma=[v.hat() for v in A]
    def derivative(j,v):
        return -v.diff(p) if j==0 else i*[0,q,0,k][j]*v
    D=[p*(derivative(j,T)+Gamma[j]*T-T*Gamma[j]) for j in ind]
    alpha=[a*v for v in inverse(D)]
    def dF(j,k):
        return (derivative(j,alpha[k])-derivative(k,alpha[j])+Gamma[j]*alpha[k]-Gamma[k]*alpha[j]).expand()
    F=M.hstack(*[dF(j,k) for j,k in pairs])
    beta=-p*p*(F[:,3:]-i*F[:,:3])/2
    rows=[i*(beta[2,0]-beta[0,2])/2,beta[0,0]-beta[1,1],(beta[0,2]+beta[2,0])/2]
    row02,rowP,row13=[v.expand() for v in rows]
    zero(rowP.subs(q,0))
    def imag(v):
        pos=v.subs(b0,R+i*I)
        neg=v.subs({q:-q,k:-k}).conjugate().subs(b0,R-i*I)
        return (pos-neg)/(2*i)
    zero(imag(row02)+3*k*p*p*q*R/2)
    zero(imag(rowP)-p*p*q*q*I)
    zero(imag(row13)+k*p*p*q*I/2)
    print("The 02, 11-22, 13 Fourier rows independently confirm both transverse constraints.")
if __name__=="__main__":
    fourier()
