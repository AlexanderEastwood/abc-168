"""Exact symbol and plane checks for riccihopf.md."""
from itertools import combinations, permutations, product
from random import Random
if not __debug__:
    raise RuntimeError("Use Python without -O.")

I=range(4)
g=(-1,1,1,1)
rng=Random(49)


def det(Z):
    d=0
    n=len(Z)
    for p in permutations(range(n)):
        a=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        for i in range(n):
            a*=Z[i][p[i]]
        d+=a
    return d


def symbol(k,A,B):
    a=sum(g[i]*A[i][i] for i in I)
    b=sum(g[i]*B[i][i] for i in I)
    x=[sum(A[i][j]*g[j]*k[j] for j in I) for i in I]
    y=[sum(B[i][j]*g[j]*k[j] for j in I) for i in I]
    s=sum(g[i]*k[i]**2 for i in I)
    ab=sum(g[i]*g[j]*A[i][j]*B[i][j] for i in I for j in I)
    return sum(g[i]*(2*x[i]*y[i]-k[i]*(a*y[i]+b*x[i])) for i in I)+s*(a*b-ab)


def gram(k,W):
    return [[symbol(k,A,B) for A in W] for B in W]


def unit(i,j):
    return [[int((a,b) in ((i,j),(j,i))) for b in I] for a in I]


off=[unit(i,j) for i,j in combinations(I,2)]
diag=[unit(i,i) for i in I]
assert det(gram([4,1,1,1],off))
assert det(gram([4,1,1,1],diag))

J=[[int(i!=j) for i in range(3)] for j in range(3)]
assert det(J)==2
for i,j in product(range(3),repeat=2):
    assert sum(J[i][k]*(1-2*int(k==j)) for k in range(3))==2*int(i==j)

for trial in range(256):
    k=[rng.randint(-10,10) for _ in I]
    y=[rng.randint(-10,10) for _ in I]
    z=[[g[i]*y[i]*int(i==j) for j in I] for i in I]
    Q=[sum(y[a]*y[b] for a,b in combinations(I,2) if i not in (a,b))
       for i in I]
    assert symbol(k,z,z)==2*sum(g[i]*k[i]**2*Q[i] for i in I)
print("Diagonal identity on 256 inputs and full-rank block exceptions verified")

# Enumerate complementary two-plane candidates and compare all four
# degeneracy tests against membership in the three paired planes.
def degenerate(x,y):
    for i in I:
        r=[x[i]*y[j]-x[j]*y[i] for j in I]
        if sum(r)**2 != 2*sum(t*t for t in r):
            return False
    return True


def special(x,y):
    for i in range(1,4):
        j,k = [t for t in I if t not in (0,i)]
        if all(v[0]==v[i] and v[j]==v[k] for v in (x,y)):
            return True
    return False


total=selected=0
for x,y in combinations(product(range(-1,2),repeat=4),2):
    if all(x[i]*y[j]==x[j]*y[i] for i,j in combinations(I,2)):
        continue
    ok=degenerate(x,y)
    assert ok==special(x,y)
    total+=1
    selected+=ok
assert selected
print("Rank-two plane tests:",total,"pairs,",selected,"paired-plane cases")

# Simultaneous index swaps time <-> i induce a permutation of normalized
# diagonal entries and a diagonal gradient in the complexified frames.
for i in range(1,4):
    boost=[[int(a==b and a not in (0,i))+1j*int({a,b}=={0,i})
            for b in I] for a in I]
    for a,b in product(I,repeat=2):
        assert sum(boost[c][a]*boost[c][b]*g[c] for c in I)==g[a]*int(a==b)
    y=[1,3,5,7]
    after=[g[a]*sum(boost[c][a]**2*y[c]*g[c] for c in I) for a in I]
    y[0],y[i]=y[i],y[0]
    assert after==y
print("All three complex axis interchanges checked on exact unit phases")
