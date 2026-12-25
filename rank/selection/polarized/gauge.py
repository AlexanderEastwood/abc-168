"""Direct first variation of the constant-curvature equation on a torus.
Synchronous Fourier mode with m=(0,0,K). All tensors in conformal coordinates.
"""
from itertools import combinations
from sympy import Matrix, eye, zeros, I, symbols, expand, diag, diff
eta,K=symbols('eta K', nonzero=True, real=True)
a=-1/eta
pair=[(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
H,P,Q=[Matrix(symbols(prefix+'0:6')) for prefix in ('h','p','q')]
def sym(entries):
    T=zeros(4)
    for idx,(i,j) in enumerate(pair): T[i,j]=T[j,i]=entries[idx]
    return T
h,hp,hpp=map(sym,[H,P,Q])
g=a**2*diag(-1,1,1,1)
dg=a**2*h
mu=range(4)
def der(u,x,variation):
    if u==0:
        return diff(x,eta)+sum(diff(x,H[j])*P[j]+diff(x,P[j])*Q[j] for j in range(6))
    return I*K*x if variation and u==3 else 0
def lower(i,j,k,v):
    G=dg if v else g
    return (der(j,G[i,k],v)+der(k,G[i,j],v)-der(i,G[j,k],v))/2
iv=g.inv()
div=-iv*dg*iv
conn=[]
for v in (0,1):
    conn.append([Matrix(4,4,lambda i,j:expand(sum(iv[i,l]*lower(l,u,j,v)+v*div[i,l]*lower(l,u,j,0) for l in mu))) for u in mu])
A,B=conn
def comm(X,Y):
    return X*Y-Y*X
def jet(u,M,v):
    return M.applyfunc(lambda x:der(u,x,v))
def const(u,v,G):
    return eye(4)[:,u]*G[v,:]-eye(4)[:,v]*G[u,:]
eq={}
for u,v in combinations(mu,2):
    bg=jet(u,A[v],0)-jet(v,A[u],0)+comm(A[u],A[v])-const(u,v,g)
    assert bg.expand()==zeros(4)
    eq[u,v]=(jet(u,B[v],1)-jet(v,B[u],1)+comm(A[u],B[v])+comm(B[u],A[v])-const(u,v,dg)).expand()
def row(i,j,u,v):
    return eq[u,v][i,j] if u<v else -eq[v,u][i,j]
def check(x):
    assert expand(x)==0,x
for i in (1,2,3):
    for j in (1,2):
        check(row(0,i,3,j)-I*K*hp[i,j]/2)
for i in (1,2):
    for j in (1,2):
        check(2*row(i,3,j,3)-K**2*h[i,j]-a*(hp[i,j]+int(i==j)*hp[3,3]))
print("First-variation Codazzi and Gauss rows agree directly.")
eqs=Matrix([x for M in eq.values() for x in M])
# Every zero mode has h'=0 by six of the spatial equations.
zrows=[]
for i,j in pair:
    r=(1+i%3) if i==j else next(jj for jj in (1,2,3) if jj not in {i,j})
    zrows.append(row(i,r,j,r).subs(K,0))
assert Matrix(zrows).jacobian(P).det().simplify()!=0
assert Matrix(zrows).subs(dict.fromkeys(P,0)).expand()==zeros(6,1)
assert eqs.subs(K,0).subs(dict.fromkeys(list(P)+list(Q),0)).expand()==zeros(96,1)
print("Zero mode leaves a constant spatial tensor.")
# Check the full nonzero-frequency residual synchronous gauge orbit.
tau,L1,L2,L3=symbols('tau L1 L2 L3')
v=Matrix([tau/a,L1,L2,L3-I*K*eta**2*tau/2])
dV=Matrix(4,4,lambda r,t:der(t,v[r],1))
L=(v[0]*g.diff(eta)+dV.T*g+g*dV)/a**2
assert L[0,:].expand()==zeros(1,4)
V=Matrix([L[r,t] for r,t in pair]).expand()
target=Matrix([2*tau,0,I*K*L1,2*tau,I*K*L2,2*tau+2*I*K*L3+K**2*eta**2*tau])
assert (V-target).expand()==zeros(6,1)
assert V.jacobian([tau,L1,L2,L3]).rank()==4
repl=dict(zip(list(H)+list(P)+list(Q), list(V)+list(V.diff(eta))+list(V.diff(eta,2))))
assert eqs.xreplace(repl).expand()==zeros(96,1)
print("All 96 mixed-index constant-curvature entries vanish on the full residual orbit.")
# Verify homogeneous connection term cancels in the spatial Bianchi projection.
p=eye(3)
M=h[1:,1:]
assert sum((p[:,j].cross(M[:,j]) for j in range(3)),zeros(3,1))==zeros(3,1)
print("The symmetric spatial Bianchi row has no algebraic connection term.")
