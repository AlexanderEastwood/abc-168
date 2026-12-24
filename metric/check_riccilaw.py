"""Einstein symbols, gauge kernel and fourth-derivative test for riccilaw.md."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product

if not __debug__:
    raise RuntimeError("Use Python without -O.")

I=range(4)
g=(-1,1,1,1)
pairs=list(combinations_with_replacement(I,2))
def dot(a,b):
    return sum(u*v*w for u,v,w in zip(a,b,g))

def ein(k,h):
    tr=sum(g[i]*h[i][i] for i in I)
    norm=dot(k,k)
    V=[dot(k,row) for row in h]
    Q=dot(k,V)-norm*tr
    return [[k[i]*V[j]+k[j]*V[i]-norm*h[i][j]-k[i]*k[j]*tr-
             int(i==j)*g[i]*Q for j in I] for i in I]

def insert(basis,row):
    for j in sorted(basis):
        if row[j]:
            row=[a-row[j]*b for a,b in zip(row,basis[j])]
    if any(row):
        pivot=next(i for i,w in enumerate(row) if w)
        basis[pivot]=[F(u,row[pivot]) for u in row]

def basis_matrix(a,b):
    return [[int((i,j) in ((a,b),(b,a))) for j in I] for i in I]

quad={}
for p in product(range(2),repeat=3):
    k=(3,)+p
    assert dot(k,k)<0
    cols=[]
    span={}
    for a,b in pairs:
        h=ein(k,basis_matrix(a,b))
        assert all(not dot(row,k) for row in h)
        cols.append([h[i][j] for i,j in pairs])
        insert(span,cols[-1])
    assert len(span)==6
    for a in I:
        h=[[k[i]*int(j==a)+k[j]*int(i==a) for j in I] for i in I]
        assert not any(map(any,ein(k,h)))
    for x,y in combinations_with_replacement(cols,2):
        insert(quad,[x[i]*y[j]+x[j]*y[i] for i,j in
                     combinations_with_replacement(range(10),2)])
assert len(quad)==55
print("Timelike Einstein symbols have rank six, 55 Ricci Hessian slots tested")

# A rank-one spatial Hessian contributes twice the polynomial symbol
# on its squared gradient. Combine gradients of f=(x1^2-x2^2)/2.
z=(0,0,0,0)
def entry(k,a,b):
    return ein(k,basis_matrix(a,b))[3][3]
u=(0,1,0,0)
v=(0,0,1,0)
s=(0,1,1,0)
assert (2*entry(u,1,1)+2*entry(v,2,2)-entry(s,1,2)+
        entry(u,1,2)+entry(v,1,2))==2
print("Linearized Einstein component 33 for df tensor df: 1")

# Linear symmetric-matrix-valued polynomials N(k) with k^i N_ij(k)=0.
# Check independent rank directly on integer probes. Also test that
# D(k)B(k)=0 leaves precisely four coefficients for constant v.
slots=[(a,b,c) for a,b in pairs for c in I]
div={}
gauge={}
for t in product(range(3),repeat=3):
    k=(5,)+t
    for j in I:
        insert(div,[k[c]*(int(b==j)*k[a]*g[a]+int(a==j and a!=b)*k[b]*g[b])
                    for a,b,c in slots])
    images={(a,b):ein(k,basis_matrix(a,b)) for a,b in pairs}
    for i,j in pairs:
        insert(gauge,[k[c]*images[a,b][i][j] for a,b,c in slots])
assert len(div)==40 and len(gauge)==36
print('Linear transverse tensors: dimension 0. Linear gauge tensors: dimension 4.')
