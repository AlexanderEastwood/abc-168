"""Whole-grid lower and upper rank certificate for side 81, lag 3. Standard Python."""
from collections import Counter
from itertools import product
from time import perf_counter
import sys

def times(row,x):
    """Planes encode residues mod 7. Double by rotating, negate by flipping."""
    a,b,c = row
    if x in (3,5,6):
        x=7-x
        nz=a|b|c
        a,b,c=nz^a,nz^b,nz^c
    if x==1:return a,b,c
    if x==2:return c,a,b
    if x==4:return b,c,a
    raise ValueError(x)

def add(row,increment):
    """Bit-sliced addition mod 7, with a final carry and 111 -> 000."""
    a,b,c=row
    x,y,z=increment
    d=a&x
    a^=x
    v=b^y
    t=(b&y)|(v&d)
    b=v^d
    v=c^z
    carry=(c&z)|(v&t)
    c=v^t
    # Inputs <=6 give totals <=12, so a single carry fold suffices.
    carry,a=a&carry,a^carry
    carry,b=b&carry,b^carry
    c^=carry
    full=a&b&c
    return a^full,b^full,c^full

def digit(row,k):
    a,b,c=row
    return ((a>>k)&1)+2*((b>>k)&1)+4*((c>>k)&1)

def neg(v):return -v[0]%81,-v[1]%81

def main():
    start=perf_counter()
    if not __debug__: raise RuntimeError('Run without -O')
    for x in range(7):
        for y in range(7):
            rx,ry=[tuple((v>>i)&1 for i in range(3)) for v in (x,y)]
            assert digit(add(rx,ry),0)==(x+y)%7
            if x:assert digit(times(ry,x),0)==x*y%7
    grid=list(product(range(81),repeat=2))
    normals=[v for v in grid if (v[0]%3 or v[1]%3) and v<neg(v)]
    assert len(grid)==6561 and len(normals)==2916
    C=len(grid)
    mask=(1<<C)-1
    pivots={}
    independent=0
    exact=[]
    shapes=Counter()
    max_abs=0
    assert len(normals)*3*2<65536
    for i,(x,y) in enumerate(normals):
        # All displacement columns, including zero, both signs and nonunits.
        # Kernel values are 2 at a center and -1 at either lag.
        hits=[(x*a+y*b)%81 for a,b in grid]
        center=int(''.join('1' if q==0 else '0' for q in hits),2)
        lag=int(''.join('1' if q in (3,78) else '0' for q in hits),2)
        # Independent exact integer encoding in base 2^16.
        # A signed column sum is strictly smaller than the radix in absolute
        # value, so a zero encoded sum implies all individual columns vanish.
        packed=sum(1<<(16*j) for j,q in enumerate(hits) if q==0)*2
        packed-=sum(1<<(16*j) for j,q in enumerate(hits) if q in (3,78))
        exact.append(packed)
        row=1<<(C+i),center|lag,lag
        while True:
            j=((row[0]|row[1]|row[2])&mask).bit_length()-1
            if j<0:break
            val=digit(row,j)
            if j not in pivots:
                pivots[j]=times(row,pow(val,-1,7))
                assert digit(pivots[j],j)==1
                independent|=1<<i
                break
            row=add(row,times(pivots[j],7-val))
        if j>=0:continue
        # Each remainder expresses one dependent row using only previous pivots.
        support=(row[0]|row[1]|row[2])>>C
        assert digit(row,C+i)==1 and support & ~independent==1<<i
        terms=0
        total=0
        while support:
            k=support.bit_length()-1
            coeff=digit(row,C+k)
            if coeff>3:coeff-=7
            max_abs=max(max_abs,abs(coeff))
            total+=coeff*exact[k]
            terms+=1
            support^=1<<k
        assert total==0, ('failed exact lift',i,terms)
        shapes[terms]+=1
    deps=sum(shapes.values())
    assert len(pivots)==len(normals)-deps
    print('N 81 lag 3 primitive normals',2*len(normals),'up to sign',len(normals),'columns',C)
    print('F7 pivots',len(pivots),'integer null relations',deps,'max |coefficient|',max_abs)
    print('relation length: count',sorted(shapes.items()))
    unique=len(set(exact))
    print('exact real rank',len(pivots),'sign-quotient nullity',deps)
    print('distinct integer rows',unique,'nullity after deduplication',unique-len(pivots))
    print('seconds',round(perf_counter()-start,3),file=sys.stderr)
if __name__=='__main__':main()
