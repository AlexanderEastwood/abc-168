"""Exact ranks of periodic projection energies. Python 3.9+ standard library."""
from itertools import product
from math import gcd


def rank(rows):
    """Rational elimination using only sparse integer rows."""
    pivots = {}
    for source in rows:
        row = dict(source)
        while row:
            j = min(row)
            if j not in pivots:
                pivots[j] = row
                break
            p = pivots[j]
            x, y = row[j], p[j]
            g = gcd(x, y)
            x, y = x//g, y//g
            if y!=1:
                row = {i:y*v for i,v in row.items()}
            for i,v in p.items():
                a = row.get(i,0)-x*v
                if a:
                    row[i]=a
                else:
                    row.pop(i,None)
            g = gcd(*row.values())
            if g>1:
                row = {i:v//g for i,v in row.items()}
    return len(pivots)


def formula(p,s,r):
    """Candidate being tested, separate from matrix construction."""
    def directions(j): return p**(j-1)*(p+1)
    def scalars(k): return p**(k-1)*(p-1)//2 if k else 1
    return directions(s+r)+sum(directions(k+r)*(scalars(k)-scalars(k-1)) for k in range(1,s+1))


def signals(n, lag):
    """Two-pixel energies. At separation 0 the two lights coincide."""
    assert lag%n
    r = []
    for sep in range(n):
        bins = [0]*n
        bins[0]+=1
        bins[sep]+=1
        e = sum((bins[(t+lag)%n]-bins[t])**2 for t in range(n))
        assert e%2==0
        r.append(e//2-2)
    return r


def cellrow(x, y, points, n, response):
    row = {}
    for i,(u,v) in enumerate(points):
        val=response[(x*u+y*v)%n]
        if val:
            row[i]=val
    return row


def full(n, lag, all_normals=False):
    """All nonzero normals or only primitive ones, without using direction charts."""
    points=[(x,y) for x,y in product(range(n),repeat=2) if (x,y)<=(-x%n,-y%n)]
    response=signals(n,lag)
    return {tuple(cellrow(x,y,points,n,response).items())
            for x,y in product(range(n),repeat=2) if (x or y) and (gcd(x,y,n)==1 or all_normals)}


def block(p,s,r,c):
    """Rank on one representative family by direct two-pixel probes."""
    n = p**(s+r)
    step = p**(r+1)
    assert gcd(c,p)==1
    points = list(product(range(0,n,p**r),range(n//step)))
    response = signals(n,c*p**r)
    def rows():
        for slope in range(0,n,step):
            for a in range(1,p**s//2+1):
                if a%p:
                    yield cellrow(a,a*slope%n,points,n,response)
    return rank(rows())


def check():
    total = 0
    print("Every primitive normal, every nonzero lag modulo sign.")
    for p,k in [(3,1),(5,1),(7,1),(11,1),(3,2),(5,2),(3,3)]:
        n = p**k
        observed = {}
        for lag in range(1,n//2+1):
            a,r = lag,0
            while a%p==0:
                a//=p
                r+=1
            rows = full(n,lag)
            if r in observed:
                assert rows==observed[r][0]
            else:
                score=rank(rows)
                assert score == formula(p,k-r,r) == block(p,k-r,r,a)*(p+1)*p**r
                observed[r] = rows,score
            total+=1
        print(f"N={n} lags={n//2} counts/ranks by valuation:",
              " ".join(f"r{r}={len(R)}/{d}" for r,(R,d) in sorted(observed.items())))
    print("whole-grid lag checks", total)
    print("Integer elimination per representative, times the proved block count.")
    for p,s,r in [(3,1,4),(3,2,3),(3,3,1),(3,3,2),(5,2,1),(5,2,2),
                   (7,2,1),(7,2,2),(11,2,1),(13,1,2),(3,4,0)]:
        d = block(p,s,r,1)
        assert d*(p+1)*p**r == formula(p,s,r)
        if p**(s+r)<=625 and s<4:
            assert block(p,s,r,2)==d
        print(f"p={p} s={s} r={r} N={p**(s+r)} block_rank={d} total={d*(p+1)*p**r}")
    print("Near misses.")
    for n,lag in [(9,3),(25,5),(27,3)]:
        primitive = full(n,lag)
        unrestricted = full(n,lag,True)
        a,b = rank(primitive),rank(unrestricted)
        print(f"N={n} lag={lag} primitive/all nonzero normals: {a}/{b}")
        assert b>a
    for n,p,r,s in [(15,15,0,1),(4,2,1,1),(8,2,1,2)]:
        lag=p**r
        got=rank(full(n,lag))
        guessed=formula(p,s,r)
        print(f"N={n} lag={lag} observed={got} extrapolated={guessed}")
        assert got!=guessed
    print("PASS")


if __name__=="__main__":
    check()
