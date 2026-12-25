"""Slow direct 3-vector version of the linearization of the determinant Hamiltonian.
No imported Hamiltonian or Fourier-matrix code. Calculations are over QQ.
"""
from sympy import Matrix, diag, Rational
from sympy.polys.matrices import DomainMatrix
from itertools import product
I=range(3)
cyc=((0,1,2),(1,2,0),(2,0,1))
def cross(a,b):
    return [a[j]*b[k]-a[k]*b[j] for i,j,k in cyc]
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def plus(*rows):
    return [sum(t) for t in zip(*rows)]
def diag3(a):
    return [[v*int(i==j) for i in I] for j,v in enumerate(a)]
def column(d,k,l,nmax=1):
    # The signal and its variation are separate. Multiplication in time is Cauchy convolution.
    sigma=lambda i: [[int(l==9*i+3*r+c) for c in I] for r in I]
    X,E=[diag3([1]*3)],[diag3(d)]
    U,V=[sigma(0)],[sigma(1)]
    B,C,Y,Z=[],[],[],[]
    def mix(R,S,n,j,m):
        return plus(*(cross(R[t][j],S[n-t][m]) for t in range(n+1)))
    def curl(M,i,j,m):
        return [k[j]*M[m][l]-k[m]*M[j][l] for l in I]
    def neg(v):return [-x for x in v]
    def div(M,n): return [[x*Rational(1,n+1) for x in r] for r in M]
    def bracket(R,S,n,j,m):return plus(mix(R,S,n,j,m),neg(mix(R,S,n,m,j)))
    def ddet(M,N):
        return sum(dot(cross(M[j],M[m]),N[i]) for i,j,m in cyc)
    result=[]
    for n in range(nmax+1):
        # B = i curl X - cof X, C = cof B. Y, Z are variations.
        B.append([neg(mix(X,X,n,j,m)) for i,j,m in cyc])
        Y.append([neg(plus(bracket(X,U,n,j,m),curl(U[n],i,j,m))) for i,j,m in cyc])
        C.append([mix(B,B,n,j,m) for i,j,m in cyc])
        Z.append([bracket(B,Y,n,j,m) for i,j,m in cyc])
        q = [[sum(dot(E[t][i],Y[n-t][j])+dot(V[t][i],B[n-t][j]) for t in range(n+1)) for j in I] for i in I]
        if n==0:
            G=plus(*(plus(cross(X[0][i],V[0][i]),cross(U[0][i],E[0][i]),[k[i]*a for a in V[0][i]]) for i in I))
            D=[q[i][j]-q[j][i] for i in I for j in I if i<j]
            H=ddet(B[0],Y[0])+ddet(E[0],V[0])
            result.append(G+D+[H])
        result.append([q[i][j]+q[j][i] for i in I for j in I if j>=i])
        if n==nmax:break
        X.append(div([mix(E,E,n,j,m) for i,j,m in cyc],n))
        E.append(div([bracket(X,C,n,j,m) for i,j,m in cyc],n))
        U.append(div([bracket(E,V,n,j,m) for i,j,m in cyc],n))
        V.append(div([plus(bracket(U,C,n,j,m),bracket(X,Z,n,j,m),curl(Z[n],i,j,m)) for i,j,m in cyc],n))
    return result
def rows(d,k,nmax):
    return [Matrix(a).T for a in zip(*(column(d,k,l,nmax) for l in range(18)))]
def test(d,k,nmax):
    r=rows(d,k,nmax)
    s=rows(d,[-x for x in k],nmax)
    M=diag(r[0],s[0])
    rank=lambda A:DomainMatrix.from_Matrix(A).rank()
    out=[rank(M)]
    for i in range(1,len(r)):
        M=M.col_join(r[i].row_join(-s[i]))
        out.append(rank(M))
        if i==2:
            omit=(10,14,15,28,32,33,9,13,17,0)
            minor=M[:,[j for j in range(36) if j not in omit]].det(method='domain-ge')
    return out, minor
if __name__=='__main__':
    for d in ((Rational(1,2),1,2),(1,1,1),(Rational(1,3),1,3)):
        for k in ((1,2,3),(6,10,9),(1,0,0),(1,1,0),(0,0,0)):
            print(d,k,test(d,k,4),flush=True)
