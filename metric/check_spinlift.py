"""Clifford relations and finite directions for spinlift.md."""
from itertools import product
from math import isqrt
if not __debug__:
    raise RuntimeError("Run without optimization.")

# Gaussian integer entries with small magnitudes exactly representable
# in a binary float. Work with unnormalized numerators throughout.
def tensor(a,b):
    return [[x*y for x in r for y in s] for r in a for s in b]

def mm(a,b):
    return [[sum(x*y for x,y in zip(r,s)) for s in zip(*b)] for r in a]

def adj(a):
    return [[x.conjugate() for x in r] for r in zip(*a)]

def add(a,b,s=1,t=1):
    return [[s*x+t*y for x,y in zip(r,v)] for r,v in zip(a,b)]

def scale(a,s):
    return [[x*s for x in r] for r in a]

I2=[[1,0],[0,1]]
X=[[0,1],[1,0]]
Y=[[0,-1j],[1j,0]]
Z=[[1,0],[0,-1]]
I=tensor(I2,I2)
g=[tensor(X,I2),tensor(Y,I2),tensor(Z,X),tensor(Z,Y),tensor(Z,Z)]
for i,j in product(range(5),repeat=2):
    assert adj(g[i])==g[i]
    assert add(mm(g[i],g[j]),mm(g[j],g[i]))==scale(I,2*int(i==j))

# Actual operators have divisors sqrt(221), 2 and 1 respectively.
U=mm(add(I,mm(g[0],g[1]),3,-2),add(I,mm(g[2],g[3]),4,-1))
V=mm(add(g[0],g[4],1,-1),add(g[1],g[3],1,-1))
W=mm(g[1],g[3])
assert mm(V,V)==scale(I,-4) and mm(W,W)==scale(I,-1)
assert mm(V,W)==scale(mm(W,V),-1)
assert mm(W,mm(U,adj(W)))==adj(U)
assert mm(U,adj(U))==scale(I,221)
columns=[add(g[0],g[1],85,204),add(g[0],g[1],-204,85),
         add(g[2],g[3],195,104),add(g[2],g[3],-104,195),scale(g[4],221)]
for i in range(5):
    assert mm(U,mm(g[i],adj(U)))==columns[i]
    assert mm(V,mm(g[i],adj(V)))==scale(g[4-i],4)
    assert mm(W,mm(g[i],adj(W)))==scale(g[i],(-1)**i)
print("Clifford relations, three induced rotations, spin squares and order sign verified")

def signs(u,v,p):
    def orient(x,y):
        return 1 if pow((x or y),(p-1)//2,p)==1 else -1
    init=orient(u,v)
    return tuple(init*orient(r,s) for r,s in [(u,(v+2*u)%p),(v,u),((-u)%p,v)])

def line(u,v,p):
    return v*pow(u,-1,p)%p if u else p

def record(u,v):
    if u%7:
        h=(1,v*pow(u,-1,49)%49)
    else:
        h=(u*pow(v,-1,49)%49,1)
    return (u*v%7,4*(v*v-u*u)%7,4*(v*v+u*u)%7,h)

table={}
for u,v in product(range(49),repeat=2):
    if not (u%7 or v%7):
        continue
    pairs=[(u,(v+2*u)%49),(v,u),((-u)%49,v)]
    data=(line(u%7,v%7,7), signs(u%7,v%7,7),[record(*q) for q in pairs])
    assert table.setdefault(record(u,v),data)==data
assert len(table)==168 and len({x[0] for x in table.values()})==8
for t,(a,s,d),(ra,rs,rd) in table.values():
    assert a==1 and s==(1 if t in (0,1,2,4,7) else -1)
    assert d==(1 if t==7 else -1)
    assert table[rs][1][1]==s and table[rd][1][2]==d==table[ra][1][2]
    assert d*table[rd][1][1]==-s*table[rs][1][2]
print("Joint sign equations checked on all 168 records")

# A factor identifying any two different coarse lines must be constant.
# By transitivity, identify the record of (1,0) with each transverse record.
states=list(table)
start=record(1,0)
pairs=0
for target in states:
    if table[target][0]==table[start][0]:
        continue
    parent={k:k for k in states}
    def find(x):
        while parent[x]!=x:
            x=parent[x]
        return x
    queue=[(start,target)]
    while queue:
        a,b=queue.pop()
        if find(a)!=find(b):
            parent[find(a)]=find(b)
            queue.extend(zip(table[a][2],table[b][2]))
    assert len({find(k) for k in states})==1
    pairs+=1
print("Identifications forcing the constant summary from the base record:",pairs)

tested=0
for p in range(3,101,2):
    if any(p%i==0 for i in range(2,isqrt(p)+1)):
        continue
    roots=[t for t in range(p) if (t*t+1)%p==0]
    if p%4==1:
        assert len(roots)==2
    else:
        assert not roots
        for t in range(p+1):
            u,v=(0,1) if t==p else (1,t)
            a,s,d=signs(u,v,p)
            assert a==1
            assert s*signs(v,u,p)[2]==-d*signs((-u)%p,v,p)[1]
    tested+=1
print("Odd primes through 100 tested:",tested)
