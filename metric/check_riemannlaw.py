"""Exact symbol tests for riemannlaw.md. No external packages."""
from itertools import product, combinations_with_replacement, permutations
from random import Random
from math import isqrt

if not __debug__:
    raise RuntimeError("Use Python without -O.")

pairs = [(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
I=range(4)
e=[[int(i==j) for j in I] for i in I]
sign=[-1,1,1,1]
rng=Random(168)

def add(a,b,c=1):
    return [x+c*y for x,y in zip(a,b)]

def wedge(a,b):
    return [a[i]*b[j]-a[j]*b[i] for i,j in pairs]

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def Omega(a,b):
    return dot(a,b[3:]+b[:3])

def outer(a,b):
    return [[x*y for y in b] for x in a]

def times(a,b):
    return [[dot(x,y) for y in zip(*b)] for x in a]

def trace(a):
    return sum(row[i] for i,row in enumerate(a))

def coords(a):
    assert not Omega(a,a)
    return [a[i]*a[j] for i,j in combinations_with_replacement(range(6),2)
            if (i,j)!=(2,5)]

# An independent lower bound on rational rank from reduction mod 1009.
mod=1009
assert all(mod%d for d in range(2,isqrt(mod)+1))

def insert(basis,row):
    row=[x%mod for x in row]
    for col,entry in enumerate(row):
        if entry:
            if col in basis:
                row[col:]=[(x-entry*y)%mod for x,y in zip(row[col:],basis[col])]
            else:
                inv=pow(entry,-1,mod)
                basis[col]=[(w*inv)%mod for w in row[col:]]
                return

squares={}
fourth={}
order=list(combinations_with_replacement(range(20),2))
for step in range(28):
    k=[rng.randint(-5,5) for _ in I]
    k[0]=1+sum(abs(x) for x in k[1:])
    jets=[wedge(k,add(e[i],e[j])) for i,j in combinations_with_replacement(range(1,4),2)]
    for a in jets:
        insert(squares,coords(a))
    for a,b in combinations_with_replacement(jets,2):
        assert Omega(a,b)==0
        x,y=coords(a),coords(b)
        insert(fourth,[x[i]*y[j]+x[j]*y[i] for i,j in order])
    if len(fourth)==189:
        break
assert len(squares)==20
assert len(fourth)==189
print("Simple squares span",len(squares),"dimensions, fourth symbol tests have rank",len(fourth),"of",len(order))

# Pairwise Hessian kernel from symmetric bilinear forms A on two-forms.
test_A={}
for _ in range(100):
    a,b=[wedge(*[[rng.randint(-5,5) for _ in I] for i in range(2)]) for j in range(2)]
    insert(test_A,[Omega(a,b)*(a[i]*b[j]+a[j]*b[i]) for i,j in
                   combinations_with_replacement(range(6),2)])
assert len(test_A)==21
print("Independent wedge-paired quadratic terms:",len(test_A))

k=add(e[0],e[3])
l=add(e[0],e[3],-1)
v=add(e[1],e[2])
U=[(1,wedge(k,e[1])),(-1,wedge(k,e[2]))]
V=[(1,wedge(l,v)),(-1,wedge(l,e[1])),(-1,wedge(l,e[2]))]

def to_form(a):
    out=[[0]*4 for _ in I]
    for (i,j),c in zip(pairs,a):
        out[i][j],out[j][i]=c,-c
    return out

def ric(R):
    return [[sum(sign[r]*to_form(a)[r][i]*to_form(a)[r][j]*z
                 for r in I for z,a in R) for j in I] for i in I]

for R in (U,V):
    assert not any(map(any,ric(R)))

def cubic(c):
    return sum(x*y*Omega(a,b)*Omega(b,c)*Omega(c,a)
               for x,a in U for y,b in V)

mixed=cubic(wedge(add(k,l),e[1]))
assert not cubic(wedge(k,e[1])) and not cubic(wedge(l,e[1]))
assert abs(mixed)==8
print("Both wave jets have zero Ricci, mixed cubic pairing:",mixed)

J=[[int(j==(i+3)%6) for j in range(6)] for i in range(6)]
D=[[int(i==j)*(-1 if i<3 else 1) for j in range(6)] for i in range(6)]
def tensor3():
    a=[[0]*3 for i in range(3)]
    for i,j in combinations_with_replacement(range(3),2):
        a[i][j]=a[j][i]=rng.randint(-4,4)
    a[2][2]=-a[0][0]-a[1][1]
    return a

for step in range(64):
    E,F=tensor3(),tensor3()
    W=[x+y for x,y in zip(E,F)]+[y+[-a for a in x] for x,y in zip(E,F)]
    JW,DW=times(J,W),times(D,W)
    assert trace(JW)==0
    assert trace(times(JW,JW))==2*(trace(times(F,F))-trace(times(E,E)))
    assert trace(times(JW,DW))==-4*trace(times(E,F))

    def component(i,j,k,l):
        if i==j or k==l:
            return 0
        return dot(wedge(e[i],e[j]),[dot(row,wedge(e[k],e[l])) for row in W])
    for i,j in product(I,repeat=2):
        assert sum(sign[r]*component(r,i,r,j) for r in I)==0
print("Ricci and both characteristic form contractions:",64,"Weyl samples")

# Mixed components of the curvature arise by prescribing K_{ij,k}.
for step in range(16):
    H=[tensor3() for _ in range(3)]
    def C(i,j,k):
        return H[k][i][j]-H[j][i][k]
    def new(i,j,k):
        return C(i,j,k)+C(j,i,k)  # 3 K_{ij,k}
    for i,j,k in product(range(3),repeat=3):
        assert new(i,j,k)-new(i,k,j)==3*C(i,j,k)

def epsilon(*idx):
    if len(set(idx))!=4:
        return 0
    return (-1)**sum(i>j for pos,i in enumerate(idx) for j in idx[pos+1:])

def dZ(i,j,k):
    return epsilon(i,j,k,0)*[0,1,-1,0][k]

test=sum(dZ(3,j,k)*dZ(k,3,j) for j,k in product(I,repeat=2))
assert abs(test)==2
print("Checked mixed curvature prescription and quartic Hessian component:",test)
# Section 8. Weyl derivatives of the on-shell Hessian.
from itertools import combinations

def weyl_basis():
    for slot in (0,1):
        for i,j in [(0,1),(0,2),(1,2),(0,0),(1,1)]:
            E=[[0]*3 for _ in range(3)]
            E[i][j]=E[j][i]=1
            if i==j:
                E[2][2]=-1
            F=[[0]*3 for _ in range(3)]
            if slot:
                E,F=F,E
            yield [x+y for x,y in zip(E,F)]+[y+[-a for a in x] for x,y in zip(E,F)]

WW=list(weyl_basis())
answer={}
Aindex=list(combinations_with_replacement(range(6),2))
def pair_row(W,a):
    # Coefficients of tr(J W A (a a^T))=a^T A W J a.
    b=[dot(row,a[3:]+a[:3]) for row in W]
    return [a[i]*b[j]+(a[j]*b[i] if i!=j else 0) for i,j in Aindex]

fixtures = [
    ((3, 3, 3, -3), (-2, -3, 3, 3)),
    ((-1, 3, -2, 2), (3, -1, 3, 0)),
    ((1, 0, -3, -1), (-2, 2, 1, -2)),
    ((3, 0, -2, 2), (2, -3, 0, 2)),
    ((0, 0, -3, 3), (2, -3, 1, 1)),
    ((2, -2, -2, -3), (-1, 1, 0, 3)),
    ((-3, 0, -2, 1), (-1, 1, -3, 1)),
    ((-3, 1, 0, 0), (-3, 2, 3, 3)),
    ((2, 2, 2, -2), (1, 0, -1, 1)),
    ((3, -1, 2, 0), (-2, -3, 2, 3)),
]
for x,y in fixtures:
    a=wedge(x,y)
    Q=[pair_row(W,a) for W in WW]
    for p,r in combinations(range(10),2):
        row=[0]*210
        row[21*p:21*(p+1)]=Q[r]
        row[21*r:21*(r+1)]=[-x for x in Q[p]]
        insert(answer,row)
    if len(answer)==208:
        break
assert len(answer)==208

def asmatrix(U):
    return [[sum(z*a[i]*a[j] for z,a in U) for j in range(6)] for i in range(6)]

def weyl_coords(W):
    x=[W[i][j+offset] for offset in (0,3)
       for i,j in ((0,1),(0,2),(1,2),(0,0),(1,1))]
    assert all(sum(u*B[i][j] for u,B in zip(x,WW))==W[i][j]
               for i,j in product(range(6),repeat=2))
    return x

k,l=add(e[0],e[3]),add(e[0],e[3],-1)
V2=[(1,wedge(l,e[1])),(-1,wedge(l,e[2]))]
for second in (V,V2):
    coeffs=weyl_coords(asmatrix(U))
    W=asmatrix(second)
    weyl_coords(W)
    def evaluate(w):
        return pair_row(W,wedge(w,e[1]))
    mixed_row=add(add(evaluate(add(k,l)),evaluate(k),-1),evaluate(l),-1)
    insert(answer,[x*y for x in coeffs for y in mixed_row])
assert len(answer)==210
print("Weyl derivative constraints: rank 208 before two wave tests, 210 after")
