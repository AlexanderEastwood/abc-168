"""Check directions, synchronized lifts and three-site shared indices."""
from itertools import product
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run without optimization.")

# Use t=7 for infinity.
def A(t):
    return (t+2)%7 if t!=7 else 7

def S(t):
    return 7-t if t in (0,7) else pow(t,-1,7)

def D(t):
    return (-t)%7 if t!=7 else 7

def sign_s(t):
    return 1 if t in (0,1,2,4,7) else -1

def sign_d(t):
    return 1 if t==7 else -1

directions=range(8)
branches=[A,lambda t:A(S(t)),lambda t:A(S(D(t)))]
for m in range(1,13):
    for t in directions:
        s=lambda x: sign_s(x)**(m%2)
        d=lambda x: sign_d(x)**(m%2)
        assert s(t)*s(S(t))==d(t)*d(D(t))==1
        assert d(t)*d(A(D(t)))==1
        assert d(t)*s(D(t))==(-1)**m*s(t)*d(S(t))
        assert S(D(t))==D(S(t))
        assert D(A(D(A(t))))==t

# On each site undo its branch. The support becomes a diagonal.
for n in range(5):
    labels=list(product(directions,repeat=n))
    updates=[{q:tuple(f(t) for t in q) for q in labels} for f in branches]
    inv=[{y:x for x,y in g.items()} for g in updates]
    support=[tuple(g[q] for g in updates) for q in labels]
    assert all(len(g)==8**n for g in inv)
    assert all(tuple(g[y] for g,y in zip(inv,row))==(q,)*3
               for q,row in zip(labels,support))
    # Every nontrivial flattening has one unique nonzero per occupied row
    # and per occupied column, hence rank 8^n.
    for i in range(3):
        assert len({row[i] for row in support})==8**n
        assert len({row[:i]+row[i+1:] for row in support})==8**n
    assert F(3,2)*(len(labels).bit_length()-1)==F(9*n,2)

# Exhaust independent direction choices for a pair. If a direction differs,
# close that identification under single-slot updates until it reaches a whole
# coordinate fiber. Symmetry lets us start at (0,0).
base=(0,0)
count=0
for other in product(directions,repeat=2):
    if other==base:
        continue
    parent={x:x for x in product(directions,repeat=2)}
    def root(x):
        while x!=parent[x]:
            x=parent[x]
        return x
    todo=[(base,other)]
    while todo:
        x,y=todo.pop()
        if root(x)==root(y):
            continue
        parent[root(x)]=root(y)
        for f in branches:
            todo.append(((f(x[0]),x[1]),(f(y[0]),y[1])))
            todo.append(((x[0],f(x[1])),(y[0],f(y[1]))))
    assert len({root(x) for x in parent})==8**other.count(0)
    count+=1
assert count==63
print("Corrected joint signs for group sizes 1 through 12 and all eight directions")
print("Independent direction pairs: 63 nontrivial identifications checked")
print("Three local inverses and all cut ranks checked through 4096 diagonal terms")
print("Two separate slots require 64 labels, one synchronized pair requires 1")

# Explicit three-site restriction, checking all surviving terms by a join.
# Small parameters suffice to test the construction independently of the
# asymptotic choice. Use arbitrary truncation as well as the full family.
from collections import defaultdict
for d,b in ((2,3),(3,3),(4,3)):
    shells=defaultdict(list)
    for v in product(range(b),repeat=d):
        shells[sum(x*x for x in v)].append(sum(x*(2*b)**i for i,x in enumerate(v)))
    P=max(shells.values(),key=len)
    L=(2*b)**d
    assert len(P)*d*b*b>=b**d
    assert all(p==q or p+q!=2*r for p,q,r in product(P,repeat=3))
    for size in (8,L*len(P)//2,L*len(P)):
        marks=[(x,x+p,x+2*p) for x in range(L) for p in P][:size]
        left={(i,j):z for z,(i,j,k) in enumerate(marks)}
        right={(j,k):z for z,(i,j,k) in enumerate(marks)}
        side={(i,k):z for z,(i,j,k) in enumerate(marks)}
        assert len(left)==len(right)==len(side)==size
        next_k=defaultdict(list)
        for j,k in right:
            next_k[j].append(k)
        actual=[(z,right[j,k],side[i,k]) for (i,j),z in left.items()
                for k in next_k[j] if (i,k) in side]
        assert sorted(actual)==[(i,i,i) for i in range(size)]
for n in range(1,513):
    d=1
    while 2**(2*d*d-d)<d*8**n:
        d+=1
    b=2**d
    L=(2*b)**d
    assert L*b**d>=d*b*b*8**n
print("Exact three-wire diagonal extraction checked for nine sets of marked triples")
print("Integer capacity bound checked for 1 through 512 records")
