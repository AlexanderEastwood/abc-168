"""Component checks for realscale.md. Standard library, exact rational/short Gaussian integer arithmetic."""
from fractions import Fraction as Q
from itertools import product, permutations

I = range(3)
J = range(4)
pairs = [(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
triples = [(1,2,3),(0,2,3),(0,3,1),(0,1,2)]

def eps(p):
    if len(set(p)) != len(p):
        return 0
    return (-1)**sum(x>y for j,x in enumerate(p) for y in p[j+1:])

def matrix(fn):
    return [[fn(i,j) for j in I] for i in I]

def wedge(x,j,t):
    """x wedge Sigma_j on ordered triple t."""
    s=0
    for m in I:
        b,c=t[(m+1)%3],t[(m+2)%3]
        for q,h in ((j,-1j),(j+3,1)):
            s+=h*x[t[m]]*(int((b,c)==pairs[q])-int((c,b)==pairs[q]))
    return s

def response(k,M,a):
    # a is twice the chiral connection response to the first derivative k tensor M.
    for i,t in product(I,triples):
        lhs=sum(eps((i,j,l))*wedge(a[j],l,t) for j,l in product(I,repeat=2))
        rhs=-2*sum(M[i][j]*wedge(k,j,t) for j in I)
        assert lhs==rhs
    def F(i,j):
        r,s=pairs[j]
        return k[r]*a[i][s]-k[s]*a[i][r]
    # Four times the opposite-chirality projection.
    return matrix(lambda i,j:F(i,j+3)-1j*F(i,j))

def symbols():
    E=matrix(lambda i,j:int(i==j))
    k=(1,0,0,-1)
    a=[[0,1j,1,0],[0,-1,1j,0],[-1j,0,0,1j]]
    assert response(k,E,a)==[[2,-2j,0],[2j,2,0],[0,0,0]]
    for x,y in product(I,repeat=2):
        if x>y:
            continue
        M=matrix(lambda i,j:int((min(i,j),max(i,j))==(x,y)))
        L=matrix(lambda i,j:(x==y)*E[i][j]-2*M[i][j])
        a=[[0]+[1j*z for z in row] for row in L]
        assert response((1,0,0,0),M,a)==L
    print("Null scalar symbol and six independent temporal responses verified")

def phases():
    # (3+4i)^n by integer recurrence, clearing denominator 5^n.
    a,b=1,0
    for n in range(1,201):
        a,b=3*a-4*b,4*a+3*b
        assert b and a*a+b*b==25**n
        assert pow(4,n,5)!=0
    assert 2**2%5==(-1)%5
    # Rotation sending (x,y,z) -> (x,-y,-z) is pi around x.
    v=((1,1j,0),(1,-1j,0),(0,1,1j))
    M=[matrix(lambda i,j:t[i]*t[j]) for t in v]
    r=(1,-1,-1)
    for j,k in enumerate([1,0,2]):
        assert matrix(lambda a,b:r[a]*r[b]*M[j][a][b])==M[k]
    print("Phase obstruction through order 200 and axial label swap verified")
    return M

def det(m):
    n=range(len(m))
    def term(p):
        t=eps(p)
        for j in n:
            t*=m[j][p[j]]
        return t
    return sum(term(p) for p in permutations(n))

def invariants(M):
    # Remove the common phase lambda. Entries below are small Gaussian integers.
    count=0
    for a,b,u,v in product(range(-2,3),repeat=4):
        d=u+1j*v
        Y=matrix(lambda i,j:a*M[0][i][j]+b*M[1][i][j]+d*M[2][i][j])
        q=sum(Y[i][j]*Y[j][i] for i,j in product(I,repeat=2))
        assert q==8*a*b-2*d*(a+b)
        assert det(Y)==4*a*b*d
        count+=1
    # Real Jacobian in x=ab, y=a+b, u=Re d, v=Im d at x=2,y=3,u=0,v=1.
    jac=[[8,0,-6,0],[0,-2,0,-6],[0,0,8,0],[4,0,0,8]]
    assert det(jac)==-1024 and det([[2,1],[1,1]])==1
    print(count,"invariant pairs, nonzero real Jacobian and distinct-root example")
    q,d=16-6j,8j
    assert q**3!=54*d**2

def metrics():
    count=0
    for j in range(3,55):
        k=Q(j-1,j)
        dk=3*(1-k*k)/2
        h=(3-k*k)/(2*k)
        dh=-(3/(k*k)+1)*dk/2
        H=(h,k,k)
        dH=(dh,dk,dk)
        assert sum(x*x+dx for x,dx in zip(H,dH))==3
        for x,dx in zip(H,dH):
            assert dx+sum(H)*x==3
        assert dh+h*h==k*k and dk+k*k==h*k
        m=h*k
        dm=h*dk+k*dh
        A,B=k**4,m*m
        dA,dB=4*k**3*dk,2*m*dm
        u=(A-B)/(A+2*B)
        du=3*(B*dA-A*dB)/(A+2*B)**2
        assert u<0 and du>0 and h>k
        # Divide the spatial Ricci components by exp(-2 omega).
        for c in (Q(1),Q(-2,3)):
            w=-6*c*u*du
            for dw in (Q(0),Q(5,7)):
                ric=[dx+dw-w*(x+w)+(sum(H)+3*w)*(x+w) for x,dx in zip(H,dH)]
                assert ric[0]-ric[1]==2*w*(h-k)!=0
                count+=1
    print(count,"anisotropic clock checks, Einstein before rescaling and unequal Ricci afterward")

if __name__=='__main__':
    symbols()
    invariants(phases())
    metrics()
