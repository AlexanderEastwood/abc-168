"""One-speed tests and schedules. Integer and rational arithmetic only."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product

AXES=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))
CUBE=tuple(product((-1,1),repeat=3))
MOVES={'A':(1,0,2,1),'B':(0,1,1,2),'C':(0,1,-1,2)}
ROOTS=((1,0),(1,1),(1,2),(0,1))


def step(p,c,m):
    a,b,d,e=MOVES[c]
    u,v=p
    return ((a*u+b*v)%m,(d*u+e*v)%m)


def path(word,root):
    u,v=root
    sign=1
    for c in ' '+word:
        if c!=' ':
            u,v=step((u,v),c,3)
            if c=='B':
                sign*=-1
        yield tuple(sign*a for a in AXES[(v*u)%3 if u else 3])


def polarity(a):
    x,y,z=a
    return x*y*z


def complete(vs):
    return all(len({v for v in vs if polarity(v)==s})>=3 for s in (-1,1))


def schedules():
    assert list(path('AABC',ROOTS[0]))==[(1,1,1),(-1,1,-1),(1,-1,-1),(-1,-1,-1),(1,1,-1)]
    for w,n in [('AABAA',3),('AABCC',1)]:
        S=set(path(w,ROOTS[0]))
        a,b=set(CUBE)-S
        assert complete(S) and sum(i!=j for i,j in zip(a,b))==n
    assert [complete(set(path('AABAA',j))) for j in ROOTS]==[True,True,False,False]
    for k in range(8):
        valid={w for x in product('ABC',repeat=k) for w in [''.join(x)]
               if all(complete(set(path(w,j))) for j in ROOTS)}
        if k<7:
            assert not valid
        else:
            assert 'ABABABA' in valid and len(valid)==20
    print("Cube: AABC, AABAA and AABCC confirmed, 20 shortest all-start words of length 7")


def rank(rows):
    a=[list(map(Fraction,row)) for row in rows]
    n=0
    for i in range(len(a[0])):
        piv=next((j for j in range(n,len(a)) if a[j][i]),None)
        if piv is None:
            continue
        a[piv],a[n]=a[n],a[piv]
        p=a[n]
        for j in range(n+1,len(a)):
            if a[j][i]:
                scale=a[j][i]/p[i]
                a[j]=[x-scale*y for x,y in zip(a[j],p)]
        n+=1
    return n


def cubics():
    # Verify coefficient comparison for Q(v)v=0 in the four covectors.
    terms=list(combinations_with_replacement(range(4),3))
    for adjacent in (True,False):
        L=[(0,0),(0,1),(0,2),(1,2)] if adjacent else [(0,0),(1,2),(1,3),(2,3)]
        cols=[]
        for i,j in product(range(4),repeat=2):
            f=Counter()
            if i==0:
                for p in L:
                    f[tuple(sorted(p+(j,)))]+=1
            else:
                f[tuple(sorted((i,i,j)))]+=1
                f[tuple(sorted((0,0,j)))]-=1
            cols.append([f[t] for t in terms])
        assert rank(cols)==14
        for p,q in ((1,0),(0,1)):
            if adjacent:
                coeff=[-p-q,p,q,0,-p,0,-p,0,-q,-q,0,0,0,0,0,0]
            else:
                r=[0,p,q,-p-q]
                coeff=r+[0 if j in (0,i) else -r[i] for i in (1,2,3) for j in range(4)]
            assert all(sum(x*y for x,y in zip(row,coeff))==0 for row in zip(*cols))
    for k in range(9):
        for vs in combinations(CUBE,k):
            if complete(vs):
                assert k>=6
            else:
                assert any(polarity(a)==polarity(b) for a,b in combinations(set(CUBE)-set(vs),2))
    print("Cube: both 16-coefficient systems have rank 14; all 256 subsets classified by sign counts")


def sign(p):
    return (-1)**sum(i>j for i,j in combinations(p,2))


def canon(x):
    return min(x,tuple(-a%5 for a in x))


def dot5(x,y):
    # Pair denotes a+b sqrt(5), storing five times the dot product.
    d=(x[0]*y[1]-x[1]*y[0])%5
    return (5 if x==y else -5,0) if d==0 else (0,1 if d in (1,4) else -1)


def term(edges,G,delta):
    a,b=1,0
    for edge in edges:
        c,d=G[edge]
        c+=delta
        a,b=a*c+5*b*d,a*d+b*c
    return a,b


def nonzero(poly,G,delta):
    r=s=0
    for parity,edges in poly:
        a,b=term(edges,G,delta)
        r+=parity*a
        s+=parity*b
    return bool(r or s)


def icosa():
    labels=sorted({canon(v) for v in product(range(5),repeat=2) if any(v)})
    assert len(labels)==12
    for root in labels:
        x=root
        path5=[]
        for _ in range(6):
            path5.append(canon(x))
            x=step(x,'B',5)
        assert len(set(path5))==6
        assert all(dot5(path5[i],path5[i+3])==(-5,0) for i in range(3))
    dets=[[(sign(p),tuple(zip(f,p))) for p in permutations(f)] for f in combinations(range(5),4)]
    cycles=[(sign(p),tuple(zip(p,p[1:]+p[:1]))) for p in permutations(range(5))
            if p[0]==0 and p[1]<p[-1]]
    count=full=0
    for vs in combinations(labels,5):
        G={(i,j):dot5(vs[i],vs[j]) for i,j in product(range(5),repeat=2)}
        count+=1
        if not all(nonzero(det,G,5) for det in dets):
            continue
        full+=1
        assert all(not nonzero(cycles,G,-5*z) for z in range(2,8))
    assert count==792 and full>0
    print("Icosahedron:",count,"sets of five,", full,"with every four independent, all fail")
    print("BBBBB gives three antipodal pairs from all 12 labels")


if __name__=="__main__":
    schedules()
    cubics()
    icosa()
