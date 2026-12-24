"""Pointwise algebra in waverigidity.md. Small Gaussian integers and dyadic halves."""
from itertools import permutations, product
from math import factorial

I = range(3)
J = range(4)
pairs = [(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
triples = [(1,2,3),(0,2,3),(0,3,1),(0,1,2)]

def eps(seq):
    if len(set(seq)) != len(seq):
        return 0
    return (-1)**sum(b<a for j,a in enumerate(seq) for b in seq[j+1:])

def wedge(i,t,A):
    # epsilon_ijk a_j wedge Sigma_k on ordered triple t
    z = 0
    for j,k in product(I,repeat=2):
        for l in I:
            b,c = t[(l+1)%3], t[(l+2)%3]
            sig = 0
            for m,h in ((k,-1j),(k+3,1)):
                sig += h*(int((b,c)==pairs[m])-int((c,b)==pairs[m]))
            z += eps((i,j,k))*A[j][t[l]]*sig
    return z

def matrix(a):
    return [[a(i,j) for j in I] for i in I]

def rank_mod(rows):
    # A nonzero minor after reduction i->10 mod 101 is nonzero over C.
    assert 10**2%101==100
    a = [[(int(z.real)+10*int(z.imag))%101 for z in r] for r in rows]
    p=0
    for j in range(len(a[0])):
        k=next((k for k in range(p,len(a)) if a[k][j]),None)
        if k is None:
            continue
        a[p],a[k]=a[k],a[p]
        for k in range(p+1,len(a)):
            a[k]=[(x*a[p][j]-y*a[k][j])%101 for x,y in zip(a[k],a[p])]
        p+=1
    return p

rows=[]
for b in range(12):
    a=[[int(b==4*j+l) for l in J] for j in I]
    row=[wedge(i,t,a) for i,t in product(I,triples)]
    rows.append(row)
    tr=sum(a[j][j+1] for j in I)
    for i in I:
        assert row[4*i]==sum(eps((i,j,k))*a[j][k+1] for j,k in product(I,repeat=2))
        for l in I:
            assert row[4*i+l+1]==sum(eps((i,j,l))*a[j][0] for j in I)+1j*((i==l)*tr-a[l][i+1])
assert rank_mod(rows)==12

out=[]
for u,v in product(I,repeat=2):
    if u>v: continue
    M=matrix(lambda i,j:int((min(i,j),max(i,j))==(u,v)))
    # Work with twice M to avoid denominators.
    L=matrix(lambda i,j:1j*((i==j)*(u==v)-2*M[i][j]))
    a=[[0]+r for r in L]
    for i in I:
        assert [wedge(i,t,a) for t in triples]==[0]+[-2*m for m in M[i]]
    out.append([-1j*x for r in L for x in r])
assert rank_mod(out)==6
print("Closure rank 12, temporal symbol rank 6, all exterior-product signs checked")

for u,v in product(range(6),repeat=2):
    if u>v: continue
    def curv(j,k):
        return int((min(j,k),max(j,k))==(u,v))
    def F(i,j):
        return -curv(3+i,j)-1j*curv(i,j)
    b=matrix(lambda i,j:F(i,j+3)-1j*F(i,j))
    for i,j in product(I,repeat=2):
        assert b[i][j]==b[j][i].conjugate()
        assert b[i][j]==-curv(i+3,j+3)-curv(i,j)+1j*(curv(i+3,j)-curv(i,j+3))
print("Hermitian opposite block checked on all 21 pair-symmetric basis tensors")

def dyad(x):
    return matrix(lambda i,j:x[i]*x[j])
def det(m):
    return sum(eps(p)*m[0][p[0]]*m[1][p[1]]*m[2][p[2]] for p in permutations(I))
def mul(x,y):
    return matrix(lambda i,j:sum(x[i][k]*y[k][j] for k in I))
M,N,D=map(dyad,([1,1j,0],[1,-1j,0],[0,1,1j]))
R=matrix(lambda i,j:(i==j)*(1 if i==0 else -1))
assert mul(R,mul(M,R))==N and mul(R,mul(D,R))==D
for m in (M,N,D):
    assert mul(m,m)==[[0]*3 for i in I]
for a,b,d in product(range(-3,4),repeat=3):
    Y=matrix(lambda i,j:a*M[i][j]+b*N[i][j]+d*D[i][j])
    assert det(Y)==4*a*b*d
    assert sum(mul(Y,Y)[i][i] for i in I)==8*a*b-2*d*(a+b)
assert det([[8,-4,0],[0,4,0],[0,0,1]])==32
print("Three-dyad invariant formulas, rotation and Jacobian 32 verified")

# Polarization: alternating finite differences isolate the multilinear term.
# The product in each summand is a product of n distinct linear forms.
for n in range(2,8):
    data=[[1+(i+j*j)%4 for j in range(n)] for i in range(n)]
    def mult(x):
        p=1
        for y in x: p*=y
        return p
    lhs=sum((-1)**(n-sum(b))*mult(sum(x*y for x,y in zip(row,b)) for row in data)
            for b in product((0,1),repeat=n))
    rhs=sum(mult(row[i] for i,row in zip(p,data)) for p in permutations(range(n)))
    assert lhs==rhs and len(list(permutations(range(n))))==factorial(n)
k=(1,0,0,-1)
l=(1,0,0,1)
for i,j in product(J,repeat=2):
    assert k[i]*k[j]+l[i]*l[j]+k[i]*l[j]+l[i]*k[j]==4*(i==j==0)
print("Polarization degrees 2 through 7, pure and mixed null derivatives recover time")
