"""Exact fixed-wavevector tests on canonical Bianchi I data (SymPy).
See README.md for the assumptions and the two imaginary units.
No constraints are read from the disputed transformed-field formulas.
"""
from sympy import kronecker_product, Matrix, Rational, eye, zeros, diag
from sympy.polys.matrices import DomainMatrix

I = range(3)
def cross(v):
    a,b,c = v
    return Matrix([[0,-c,b],[c,0,-a],[-b,a,0]])

def cof(v):
    return Matrix([v[(i+1)%3]*v[(i+2)%3] for i in I])

def jac(v):
    d = zeros(9)
    for i in I:
        for j in I:
            if i != j:
                d[4*i,4*j] = v[3-i-j]
                d[3*i+j,3*j+i] = -v[3-i-j]
    return d

def conv(x,y,n):
    return sum((x[j]*y[n-j] for j in range(n+1)),zeros(x[0].rows,y[0].cols))

def diagcof(v,n):
    return sum((jac(v[j])[::4,::4]*v[n-j] for j in range(n+1)),zeros(3,1))/2

def stack(*matrices):
    return Matrix.vstack(*matrices)

def sector(d,k,order):
    # Rows are spatial. Background X=A/i and E are diagonal.
    X,E = [Matrix([1]*3)], [Matrix(d)]
    B,CB,DX,DE,DB,L = [],[],[eye(18)[:9,:]],[eye(18)[9:,:]],[],[]
    curl = kronecker_product(-cross(k),eye(3))
    rows = []
    for n in range(order+1):
        B.append(-diagcof(X,n))
        CB.append(diagcof(B,n))
        L.append((curl if n==0 else zeros(9))-jac(X[n]))
        DB.append(conv(L,DX,n))
        # Variation of E B^T, without restricting off-diagonal entries.
        Q = zeros(9,18)
        for i in I:
            for j in I:
                Q[3*i+j,:] = sum((B[t][j]*DE[n-t][3*i+j,:]+E[t][i]*DB[n-t][3*j+i,:]
                                   for t in range(n+1)),zeros(1,18))
        rows.append(stack(*(Q[3*i+j,:]+Q[3*j+i,:] for i in I for j in range(i,3))))
        if n==0:
            gauss = sum((cross(eye(3)[:,i])*(X[0][i]*DE[0][3*i:3*i+3,:]-
                           E[0][i]*DX[0][3*i:3*i+3,:])+k[i]*DE[0][3*i:3*i+3,:]
                         for i in I),zeros(3,18))
            diffeo = stack(*(Q[3*i+j,:]-Q[3*j+i,:] for i in I for j in range(i+1,3)))
            H = cof(E[0]).T*DE[0][::4,:]+CB[0].T*DB[0][::4,:]
            constraints = stack(gauss,diffeo,H)
        if n==order:
            break
        X.append(diagcof(E,n)/(n+1))
        E.append(conv([jac(v)[::4,::4] for v in X],CB,n)/(n+1))
        DX.append(conv(list(map(jac,E)),DE,n)/(n+1))
        dcb = [conv(list(map(jac,B)),DB,t) for t in range(n+1)]
        DE.append((conv(list(map(jac,CB)),DX,n)-conv(L,dcb,n))/(n+1))
    return constraints,rows

def rank(m):
    return DomainMatrix.from_Matrix(m).rank()

def test(d,k,order=4):
    h,r = sector(d,k,order)
    g,s = sector(d,[-x for x in k],order)
    M=diag(h,g)
    ranks=[rank(M)]
    for u,v in zip(r,s):
        M=stack(M,u.row_join(-v))
        ranks.append(rank(M))
    return ranks

if __name__=="__main__":
    for d in ((1,1,1),(Rational(1,2),1,2),(Rational(1,3),1,3)):
        for k in ((0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,2,3),(6,10,9)):
            print("d",tuple(map(str,d)),"wave",k,"ranks",test(d,k),flush=True)
