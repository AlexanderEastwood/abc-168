"""Finite audits of the order obstruction. No third-party packages."""
from fractions import Fraction as Q
from itertools import combinations, product


def mixed(p):
    q = p*p
    def label(x,y):
        pair = min((x%p,y%p),(-x%p,-y%p))
        line = (0,y*pow(x,-1,q)%q) if x%p else (1,x*pow(y,-1,q)%q)
        return pair,line
    base = {label(x,y):(x,y) for x,y in product(range(q),repeat=2) if x%p or y%p}
    ix = {v:j for j,v in enumerate(sorted(base))}
    moves = [[],[],[]]
    for v in sorted(base):
        x,y = base[v]
        for perm,t in zip(moves,((x,2*x+y),(y,x+2*y),(y,2*y-x))):
            perm.append(ix[label(*t)])
    for perm in moves:
        assert sorted(perm)==list(range(len(ix)))
    return moves


def orbits(moves):
    n = len(moves[0])
    unvisited = set(product(range(n),repeat=2))
    out = []
    while unvisited:
        x = unvisited.pop()
        seen,stack = {x},[x]
        while stack:
            a,b = stack.pop()
            for p in moves:
                z = p[a],p[b]
                if z in unvisited:
                    unvisited.remove(z)
                    stack.append(z)
                    seen.add(z)
        assert {x for x,y in seen}==set(range(n))
        out.append(seen)
    return out


def test(moves):
    n = len(moves[0])
    blocks = orbits(moves)
    def cost(R):
        alpha = Q(len(R),n*n)
        D = sum(Q(m*(len(b)-m),len(b)*n*n) for b in blocks for m in [len(R&b)])
        assert 3*n*D>=(n+1)*alpha
        lost = sum((p[i],p[j]) not in R for i,j in R for p in moves)
        assert lost or not R
        return Q(lost,len(moves)*n*n),D
    if n==4:
        count = 0
        for signs in product(range(3),repeat=6):
            R = {(a,b) if s==1 else (b,a) for s,(a,b) in zip(signs,combinations(range(n),2)) if s}
            if all((a,d) in R for a,b in R for c,d in R if b==c):
                cost(R)
                count += 1
        assert count==219
        print("All",count,"strict partial orders on four points passed.")
    for step in (1,2,3,n-1):
        cost({(x,y) for x in range(n) for y in range(x+step,n,step)})
    loss,D = cost(set(combinations(range(n),2)))
    if len(moves)==1:
        assert D==Q(n*n-1,6*n*n) and 3*n*D==(n+1)*Q(n-1,2*n)
        assert loss==Q(n-1,n*n)
    else:
        print("points",n,"pair orbits",len(blocks),"lex order losses, ABC and group",loss,D)


def digits(p):
    for k in range(2,6):
        q = p**k
        assert (2*pow(2,-1,q))%q==1
        def fraction(x):
            return sum(Q((x//p**j)%p,p**(j+1)) for j in range(k))
        assert fraction(p-1)-fraction(-2)==Q(1,q)
        assert fraction(-1)-fraction(p)==1-Q(1,q)-Q(1,p*p)
        assert pow(1+p,p**(k-1),q)==1 and pow(1+p,p**(k-2),q)!=1
    vals = {tuple((c-2*a*t-b*t*t)%p for t in (3,5,7))
            for a,b,c in product(range(p),repeat=3)}
    assert len(vals)==p**3


def finite_bound():
    # Every finite poset admits a linear extension. Check all relations
    # consistent with the displayed labelling on up to six elements.
    tested = 0
    for n in range(2, 7):
        pairs = list(combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            R = {pair for i, pair in enumerate(pairs) if mask >> i & 1}
            if any((a,d) not in R for a,b in R for c,d in R if b==c):
                continue
            tested += 1
            d = [sum(u==i for u,v in R) for i in range(n)]
            b = [sum(v==i for u,v in R) for i in range(n)]
            for x in range(n):
                for s in range(n+1):
                    assert sum(u==x and d[v]<s for u,v in R) >= min(d[x],s)
            def variation(v):
                return sum(abs(x-y) for x,y in combinations(v,2))
            assert (n+1)*len(R) <= 2*variation(d)+variation(b)
    assert tested == 5230
    print(tested, "naturally labelled strict orders passed the degree bounds.")


if __name__=="__main__":
    finite_bound()
    for p in (3,5,7):
        digits(p)
        test(mixed(p))
    # Four mod-3 signed primitive pairs from the actual A, B, C actions.
    m = mixed(3)
    test([[u[3*j]//3 for j in range(4)] for u in m])
    for n in (5,11,31):
        test([[(x+1)%n for x in range(n)]])
    print("Digit, recurrence and cyclic comparison tests passed.")
