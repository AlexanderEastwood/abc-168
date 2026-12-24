"""Check the two Killing field Ricci reduction with exact rational jets."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_beam import curvature, zero, inverse

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

rng = Random(1556)
V, H = (0,1), (2,3)

def rand():
    return Q(rng.randint(-9,9), 7)

def mul(a,b):
    return [[sum(a[i][k]*b[k][j] for k in V) for j in V] for i in V]

def test():
    # b=B^T diag(-a,d) B, with a,d>0. In the chosen gauge A=0 at this point.
    f,g,h,j=rand(),rand(),rand(),rand()
    while f*j==g*h:
        j+=1
        if f==0:
            f=1
    a,d=1+rand()**2,1+rand()**2
    b=[[d*h*h-a*f*f,d*h*j-a*f*g],[d*h*j-a*f*g,d*j*j-a*g*g]]
    w=inverse(b)
    p=1+rand()**2
    dp,ddp=zero(4),zero(4,4)
    db,ddb=zero(4,2,2),zero(4,4,2,2)
    da,dda=zero(4,2,4),zero(4,4,2,4)
    for i in H:
        dp[i]=rand()
        for a,v in product(V,H):
            da[i][a][v]=rand()
        for a,c in product(V,V):
            db[i][a][c]=db[i][c][a]=rand()
        for j in H:
            ddp[i][j]=ddp[j][i]=rand()
            for a,v in product(V,H):
                dda[i][j][a][v]=dda[j][i][a][v]=rand()
            for a,c in product(V,V):
                t=rand()
                ddb[i][j][a][c]=ddb[i][j][c][a]=t
                ddb[j][i][a][c]=ddb[j][i][c][a]=t
    g,dg,ddg=zero(4,4),zero(4,4,4),zero(4,4,4,4)
    for a,c in product(V,V):
        g[a][c]=b[a][c]
        for i,j in product(H,H):
            dg[i][a][c]=db[i][a][c]
            ddg[i][j][a][c]=ddb[i][j][a][c]
    for a,m,i,j in product(V,H,H,H):
        dg[i][a][m]=dg[i][m][a]=sum(b[a][c]*da[i][c][m] for c in V)
        ddg[i][j][a][m]=ddg[i][j][m][a]=sum(
            b[a][c]*dda[i][j][c][m]+db[i][a][c]*da[j][c][m]+db[j][a][c]*da[i][c][m]
            for c in V)
    for m,n,i,j in product(H,repeat=4):
        g[m][n]=p*(m==n)
        dg[i][m][n]=dp[i]*(m==n)
        ddg[i][j][m][n]=ddp[i][j]*(m==n)+sum(b[a][c]*(
            da[i][a][m]*da[j][c][n]+da[j][a][m]*da[i][c][n]) for a,c in product(V,V))
    ric,_=curvature(g,dg,ddg)
    # Compute (d_i q)/r without extracting square roots.
    B=[mul(w,d) for d in db]
    l=[sum(x[a][a] for a in V)/2 for x in B]
    F=[da[2][a][3]-da[3][a][2] for a in V]
    G=[sum(b[a][c]*F[c] for c in V) for a in V]
    for a in V:
        for i,j,sgn in ((2,3,1),(3,2,-1)):
            dq=(l[j]-dp[j]/p)*G[a]+sum(
                db[j][a][c]*F[c]+b[a][c]*(dda[j][2][c][3]-dda[j][3][c][2]) for c in V)
            assert 2*p*ric[a][i]==sgn*dq
    for a,c in product(V,V):
        term=sum(ddb[i][i][a][c]+l[i]*db[i][a][c]-mul(db[i],B[i])[a][c] for i in H)
        assert 2*p*ric[a][c]==-term+G[a]*G[c]/p
    delta=sum(ddp[i][i]/p-dp[i]**2/p**2 for i in H)
    for i,j in product(H,H):
        trace=sum(mul(B[i],B[j])[a][a] for a in V)
        dl=(sum(mul(w,ddb[i][j])[a][a] for a in V)-trace)/2
        hess=dl-(dp[i]*l[j]+dp[j]*l[i]-(i==j)*sum(dp[k]*l[k] for k in H))/(2*p)
        assert ric[i][j]==-(i==j)*(delta+sum(G[a]*F[a] for a in V)/p)/2-hess-trace/4
    # The extra quadratic term in the S equation is scalar.
    for i in H:
        T=[[B[i][a][c]-(a==c)*l[i] for c in V] for a in V]
        M=mul(T,T)
        assert M[0][1]==M[1][0]==0 and M[0][0]==M[1][1]

for k in range(28):
    test()
print("PASS 28 exact two-Killing Ricci reductions, including angular shifts and Lorentzian mixing")
