"""Symbolic gauge transport on diagonal backgrounds. Run beside ranks.py and gauge.py."""
from sympy import Matrix, symbols, eye, zeros, diag, kronecker_product, expand
from ranks import cross,cof,jac,stack,I
from gauge import gauge
x,y,z,e,f,g,t=symbols('x y z e f g t')
k=Matrix(symbols('a b c'))
X0=Matrix([x,y,z]); E0=Matrix([e,f,g])
def block(k):
    dX=eye(18)[:9,:];dE=eye(18)[9:,:]
    X=X0+t*cof(E0)
    E=E0+t*jac(X0)[::4,::4]*cof(-cof(X0))
    B=-cof(X)
    L=kronecker_product(-cross(k),eye(3))-jac(X)
    dB=L*dX
    Q=zeros(9,18)
    for i in I:
        for j in I:
            Q[3*i+j,:]=B[j]*dE[3*i+j,:]+E[i]*dB[3*j+i,:]
    R=stack(*(Q[3*i+j,:]+Q[3*j+i,:] for i in I for j in range(i,3)))
    G=sum((cross(eye(3)[:,i])*(X[i]*dE[3*i:3*i+3,:]-E[i]*dX[3*i:3*i+3,:])+k[i]*dE[3*i:3*i+3,:] for i in I),zeros(3,18))
    D=stack(*(Q[3*i+j,:]-Q[3*j+i,:] for i in I for j in range(i+1,3)))
    H=cof(E).T*dE[::4,:]+cof(B).T*dB[::4,:]
    W=stack(jac(E0)*dE,(jac(cof(-cof(X0)))-L.subs(t,0)*jac(-cof(X0))*L.subs(t,0))*dX)
    return stack(G,D,H),R,W
h,r,U=block(k);b,s,V=block(-k)
T=gauge(h,b);T0=T.subs(t,0)
F=(diag(U,V)*T0-T.diff(t).subs(t,0)).expand()
D=diag(h,b).subs(t,0)*T0
R=(r.row_join(-s)).subs(t,0)*T0
M=zeros(10)
for j,i,sign in [(6,2,1),(7,1,-1),(8,0,1)]:
   M[i,j]=sign*cof(E0)[i]
   M[i+3,j]=-M[i,j]
   M[9,j]=-sign*k[i]
   M[j,9]=sign*k[i]*E0[i]*cof(X0)[i]
# W T0 - T0' = T0 M. This identity is polynomial, even off constraint.
assert not any((F-T0*M).expand())
assert not any(R.expand())
H=e*f*g-(x*y*z)**2
assert set(D.expand()) == {0,*[(s*u*H).expand() for u in k for s in (-2,2)]}
print('All 360 transport entries vanish identically.')
print('All reality entries vanish. Canonical residuals are zero or +/- 2 k_i H.')

# Variation of symmetric q=-E B^T in the unbarred sector.
Y=(-r.subs(t,0)*T0[:18,:]/2).expand()
Q=diag(*[E0[i]*cof(X0)[i] for i in I])
def upper(A):
    return Matrix([A[i,j] for i in I for j in range(i,3)])
assert not any(Y[:,:6])
for j,i,sign in [(6,2,1),(7,1,-1),(8,0,1)]:
    v=sign*eye(3)[:,i]
    A=v*k.T*Q+Q*k*v.T-2*k.dot(v)*Q
    assert not any((Y[:,j]-upper(A)).expand())
    assert (k.T*A*k)[0].expand()==0
P=diag(*[E0[i]**2*sum(E0[j]*X0[j] for j in I if j!=i)
        +2*X0[i]*cof(X0)[i]**3 for i in I])
assert not any((Y[:,9]-upper(P)).expand())
print('Metric variations of the six rotations, three shifts and lapse verified.')
