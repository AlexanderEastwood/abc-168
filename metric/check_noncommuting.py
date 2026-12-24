"""Rational checks of the noncommuting homogeneous metric test."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from random import Random

if not __debug__:
    raise RuntimeError("Run without optimization.")


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def tr(A):
    return list(zip(*A))


def prod(A,B):
    return [[dot(r,c) for c in tr(B)] for r in A]


def sub(A,B):
    return [[a-b for a,b in zip(u,v)] for u,v in zip(A,B)]


def diag(z):
    return [[Q(v if i==j else 0) for j in range(len(z))] for i,v in enumerate(z)]


def det(A):
    M=[[Q(x) for x in row] for row in A]
    d=Q(1)
    for i in range(len(M)):
        j=next((j for j in range(i,len(M)) if M[j][i]),None)
        if j is None:
            return Q(0)
        if j!=i:
            M[i],M[j]=M[j],M[i]
            d=-d
        d*=M[i][i]
        for j in range(i+1,len(M)):
            if M[j][i]:
                ratio=M[j][i]/M[i][i]
                for k in range(i,len(M)):
                    M[j][k]-=ratio*M[i][k]
    return d


def bracket(i,j,k):
    if len({i,j,k})<3:
        return 0
    return 2 if (j-i)%3==1 else -2


def sample():
    return Q(rng.randint(-8,8),rng.randint(1,7))


rng=Random(168)
I=range(3)
ij=list(combinations_with_replacement(I,2))
for t in range(64):
    h=list(map(Q,rng.sample(range(1,16),3)))
    K=diag([1,1,sample()])
    for i,j in combinations(I,2):
        K[i][j]=K[j][i]=sample()
    # Invariant frame connection: Ga[i][j][k]=component k of nabla_i e_j.
    Ga=[[[(bracket(i,j,k)*h[k]-bracket(j,k,i)*h[i]+bracket(k,i,j)*h[j])/(2*h[k])
          for k in I] for j in I] for i in I]
    shifts=[]
    for j in I:
        div=-sum((Ga[i][i][k]*K[k][j]+Ga[i][j][k]*K[i][k])/h[i]
                 for i,k in product(I,I))
        lie=[[-bracket(j,i,k)*h[k]-bracket(j,k,i)*h[i] for k in I] for i in I]
        assert div==-sum(lie[i][k]*K[i][k]/(2*h[i]*h[k]) for i,k in product(I,I))
        shifts.append([lie[i][k] for i,k in ij])
    # Three shift rows and the expansion row are independent.
    rows=shifts+[[2*K[i][k] for i,k in ij]]
    assert det(prod(rows,tr(rows)))!=0
    spatial=[[Q(int((i,j)==(a,b))-(h[i]/h[a] if i==j and a==b else 0))/2
              for a,b in ij] for i,j in ij]
    assert det(spatial)==-Q(1,32)
print("Invariant divergence, constraint rows and curvature controls: 64 metric trials")

g=diag([-1,1,1,1])
pairs=[(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
# X maps the three spatial axes to orthogonal target vectors.
X=[[2,0,0,0],[1,1,0,0],[2,0,2,0],[-1,0,0,3]]
M=prod(g,prod(tr(X),X))
Cz=[]
for i,j in ij:
    Z=diag([0]*4)
    Z[i+1][j+1]=Z[j+1][i+1]=Q(1)
    Y=prod(g,Z)
    C=prod(g,sub(prod(Y,M),prod(M,Y)))
    assert all(C[a][b]+C[b][a]==0 for a,b in product(range(4),repeat=2))
    Cz.append([C[a][b] for a,b in pairs])
Cz=tr(Cz)
assert det(Cz)!=0
print("Spatial curvature to commutator determinant:",det(Cz))

for i in range(32):
    a,b=sample(),sample()
    if a==b==0:
        b=Q(1)
    H=diag([-2*a]*3+[2*a]*3)
    for j in I:
        H[j][j+3]=H[j+3][j]=b
    assert det(H)==(-4*a*a-b*b)**3
    J=[list(row)+[sample() for _ in range(4)] for row in Cz]
    mob=prod(tr(J),prod(H,J))
    V=[Q(1)+sample()**2 for _ in range(4)]
    for j in range(4):
        mob[j+6][j+6]+=V[j]
    assert det(mob)==det(Cz)**2*det(H)*det(diag(V))
print("Rank-six Schur cancellation: 32 exact velocity blocks")


def product_rule(p,q):
    a,b,c,d,e,f=p
    A,B,C,D,E,F=q
    return (a*A,b*A+a*B,c*A+a*C,d*A+2*b*B+a*D,e*A+b*C+c*B+a*E,f*A+2*c*C+a*F)


def polynomial(coeff,u,v):
    U=(u,1,0,0,0,0)
    V=(v,0,1,0,0,0)
    s=tuple(b-a for b,a in zip(product_rule(V,V),product_rule(U,U)))
    t=product_rule(U,V)
    R=[0]*6
    for i,c in enumerate(coeff):
        term=(c,0,0,0,0,0)
        for j in range(len(coeff)-1):
            term=product_rule(term,t if j<i else s)
        R=[x+y for x,y in zip(R,term)]
    return R


count=0
for d in range(1,9):
    for r in range(16):
        coeff=[rng.randint(-3,3) for j in range(d+1)]
        if not any(coeff):
            coeff[0]=1
        for v in range(4*d+1):
            val,du,dv,duu,duv,dvv=polynomial(coeff,1,v)
            assert polynomial(coeff,-v,1)[0]==(-1)**d*val
            if duu*dvv-duv**2 and (du or dv):
                count+=1
                break
        else:
            raise AssertionError("No regular two-component witness")
print("Binary Hessian and quarter-turn trials:",count)

from math import factorial

# A rank-six perturbation of a general symmetric spatial block and
# a positive velocity block. Seventh differences are exactly zero.
for trial in range(8):
    A=diag([Q(1)]*10)
    for i in range(6):
        for j in range(i+1):
            A[i][j]=A[j][i]=sample()
    J=[list(row)+[Q(0)]*4 for row in Cz]
    H=diag([-2]*3+[2]*3)
    D=prod(tr(J),prod(H,J))
    values=[det([[A[i][j]+t*D[i][j] for j in range(10)] for i in range(10)])
            for t in range(8)]
    for i in range(6):
        values=[v-u for u,v in zip(values,values[1:])]
    assert values==[factorial(6)*det(Cz)**2*det(H)]*2
print("Degree-six coefficient at vanishing gradient: 8 exact determinants")
