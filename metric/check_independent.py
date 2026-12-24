"""Parent recovery by exterior-square eigenvalues. No angle rounding."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd

if not __debug__:
    raise RuntimeError("Use Python without -O.")

def children(p):
    a,b,c=p
    return ((a-2*b+2*c,2*a-b+2*c,2*a-2*b+3*c),
            (a+2*b+2*c,2*a+b+2*c,2*a+2*b+3*c),
            (-a+2*b+2*c,-2*a+b+2*c,-2*a+2*b+3*c))

def mul(z,w):
    a,b=z
    c,d=w
    return a*c-b*d,a*d+b*c

def circle(t):
    a,b,c=t
    assert a*a+b*b==c*c and gcd(a,b)==1
    return F(a,c),F(b,c)

def conj(x):
    return x[0],-x[1]

level=[(3,4,5)]
seen=set()
for r in range(8):
    after=[]
    for p in level:
        a,b,c=p
        A,B,C=children(p)
        assert A[1]-A[0]==a+b==C[0]-C[1]
        z,w=map(circle,(A,C))
        spectrum=[(1,0),z,conj(z),w,conj(w)]
        products=[mul(x,y) for x,y in combinations(spectrum,2)]
        assert products.count((1,0))==2
        # Descending argument on the upper semicircle = increasing cosine.
        pos=sorted(x for x in products if x[1]>0)
        assert len(pos)==4 and pos[0]==mul(z,w) and pos[1]==z
        assert mul(pos[0],conj(pos[1]))==w
        assert tuple(pos) not in seen
        seen.add(tuple(pos))
        after.extend((A,B,C))
    level=after
print("Distinct parent spectra recovered through depth 7:",len(seen))

pairs=list(combinations(range(5),2))
signs=[s for s in product((1,-1),repeat=5) if s.count(-1)%2==0]
for i,j in pairs:
    for k,l in pairs:
        assert sum(s[i]*s[j]*s[k]*s[l] for s in signs)==16*int((i,j)==(k,l))
print("All 100 sign-character pairings checked")
