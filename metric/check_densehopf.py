"""Exact checks for densehopf.md. Uses only the standard library."""
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod

if not __debug__:
    raise RuntimeError("Use Python without -O.")


def mm(X,Y):
    return tuple(tuple(sum(x*y for x,y in zip(a,b)) for b in zip(*Y)) for a in X)


def tr(X):
    return tuple(zip(*X))


def unit(i):
    return tuple(int(i==j) for j in range(5))


def rot(i,j,a,b,c):
    assert a*a+b*b==c*c
    M=[list(unit(k)) for k in range(5)]
    M[i][i]=M[j][j]=Q(a,c)
    M[i][j],M[j][i]=-Q(b,c),Q(b,c)
    return tuple(map(tuple,M))


def moves(a,b,c):
    return ((a-2*b+2*c, 2*a-b+2*c, 2*a-2*b+3*c),
            (a+2*b+2*c, 2*a+b+2*c, 2*a+2*b+3*c),
            (-a+2*b+2*c, -2*a+b+2*c, -2*a+2*b+3*c))


perm=(4,3,2,1,0)
I=tuple(unit(i) for i in range(5))
V=tuple(unit(i) for i in perm)
W=tuple(tuple((-1)**i*x for x in unit(i)) for i in range(5))
assert mm(V,V)==mm(W,W)==I and mm(V,W)==mm(W,V)
edges={(0,1),(2,3)}
edges|={tuple(sorted((perm[i],perm[j]))) for i,j in edges}
assert edges=={(0,1),(1,2),(2,3),(3,4)}

root=(3,4,5)
level=[root]
count=0
for depth in range(7):
    new=[]
    for triple in level:
        A,B,C=moves(*triple)
        assert gcd(A[2],C[2])==1
        assert A[2]+C[2]==6*triple[2]
        assert A[2]-C[2]==4*(triple[0]-triple[1])
        for x,y,z in (A,C):
            assert x*x+y*y==z*z and gcd(2*x,z)==1
            assert (x*x-y*y-2*x*x)%z==0
        if depth<=2:
            U=mm(rot(0,1,*A),rot(2,3,*C))
            assert mm(U,tr(U))==I and mm(mm(W,U),W)==tr(U)
        count+=1
        new.extend([A,B,C])
    level=new
print("Coprime outer hypotenuses:",count,"parents. Checked rotation relations and connected plane graph")


def record(u,v):
    if u%7:
        direction=(1,v*pow(u,-1,49)%49)
    else:
        direction=(u*pow(v,-1,49)%49,1)
    return (u*v%7,4*(v*v-u*u)%7,4*(v*v+u*u)%7,direction)


def step(u,v):
    return ((u,2*u+v),(v,u+2*v),(v,2*v-u))


table={}
for u,v in product(range(49),repeat=2):
    if u%7==v%7==0:
        continue
    before=record(u,v)
    after=tuple(record(a,b) for a,b in step(u,v))
    assert table.setdefault(before,after)==after
    assert record(u,v+98*u)==before
assert len(table)==168
for i in range(3):
    assert {x[i] for x in table.values()}==set(table)
n=49**2-7**2
# Each primitive column has 49 second columns per determinant.
size=n*49*2//2
assert size==115248
assert all(s*s%7!=6 for s in range(7))
assert [s for s in range(49) if s*s%49==1]==[1,48]
assert gcd(2,49)==1
print("All 168 records permuted by each letter, A^49 is trivial. Group size:",size)
