"""Exact off-diagonal checks of the spatial reduction by first jets."""
from sympy import Matrix, symbols, zeros, eye, I

def matrix(name):
    return Matrix(3,3,symbols(name+'0:9'))
def vector(name):
    return Matrix(symbols(name+'0:3'))
def skew(v):
    a,b,c=v
    return Matrix([[0,-c,b],[c,0,-a],[-b,a,0]])
def zero(M):
    assert all(q.expand()==0 for q in M)
def row(M,i):
    return M[i,:].T
def rows(v):
    return Matrix.hstack(*v).T
def add(seq):
    return sum(seq,zeros(3,1))
R=range(3)
triples=((0,1,2),(1,2,0),(2,0,1))
A,E=matrix('A'),matrix('E')
s,a0=vector('s'),vector('h')
dA=[matrix('U%d_'%i) for i in R]
dE=[matrix('V%d_'%i) for i in R]
ds,da0=matrix('y'),matrix('z') # coordinate derivative on first index
B=rows([row(dA[j],k)-row(dA[k],j)+row(A,j).cross(row(A,k)) for i,j,k in triples])
theta=A.T*s-a0
dtheta=rows([A.T*row(ds,i)+dA[i].T*s-row(da0,i) for i in R])
def covgrad(f,df):
    return rows([row(df,i)+row(A,i).cross(f) for i in R])
lieA=sum((s[i]*dA[i] for i in R),zeros(3))+ds*A
zero(-skew(s)*B+covgrad(a0,da0)-lieA+covgrad(theta,dtheta))
G=add(row(dE[i],i)+row(A,i).cross(row(E,i)) for i in R)
lieE=sum((s[i]*dE[i] for i in R),zeros(3))+(ds.trace()*eye(3)-ds.T)*E
W=-skew(s)*E # temporal two-form shift contribution
dW=[-skew(row(ds,i))*E-skew(s)*dE[i] for i in R]
def cov(j,k):
    return row(dW[j],k)+row(A,j).cross(row(W,k))
curlW=rows([cov(j,k)-cov(k,j) for i,j,k in triples])
# -A_0 cross E = E[A_0]_x in row notation
zero(curlW+E*skew(a0)-lieE+E*skew(theta)+s*G.T)
print("Shift and internal rotations checked on arbitrary connection and electric first jets.")
X,Y=matrix('X'),matrix('Y')
t=symbols('t')
cofactor=lambda M:M.cofactor_matrix()
J=(cofactor(X+t*Y)).diff(t).subs(t,0)
bracket=rows([row(X,j).cross(row(Y,k))-row(X,k).cross(row(Y,j)) for i,j,k in triples])
zero(I**2*bracket+J)
print("Covariant curl and cofactor derivative agree without a diagonal restriction.")

# All upper-index symmetric psi with det psi = -1. Derivative of pre-H.
l,m,n,p,q,r=symbols('l m n p q r')
psi=Matrix([[l,m,n],[m,p,q],[n,q,r]])
P=cofactor(psi)
assert (P.det()-psi.det()**2).expand()==0
zero(psi*P*psi-psi.det()*psi)
B=E*psi
Q=-E*B.T
zero(Q-Q.T)
zero(Q*cofactor(E)+E.det()*B)
zero(Q*cofactor(B)+B.det()*E)
print("Hamiltonian derivative and both temporal cofactor identities checked for general symmetric psi.")
