"""Small integer checks for the real representation and order bounds."""
from itertools import product, combinations


def product2(x, y, n):
    a,b,c,d = x
    e,f,g,h = y
    return ((a*e+b*g)%n, (a*f+b*h)%n, (c*e+d*g)%n, (c*f+d*h)%n)


def check_shears(p, j):
    q = p**j
    units = [i for i in range(q) if i%p]
    powers = {t*t*s%q for t in units for s in (-1, 1)}
    b = (p-1)*p**(j-1)//(1 if p%4==3 else 2)
    assert len(powers)==b
    for a in units:
        v = pow(a,-1,q)
        u = (1,a,0,1)
        l = (1,0,-v,1)
        w = product2(product2(u,l,q),u,q)
        assert product2(w,(0,-1,1,0),q)==(a,0,0,v)
    print("p",p,"depth",j,"eigenvalue orbit",b)


def check_kernel(q,r):
    # Count determinant-one matrices for small prime powers.
    assert q%r==0 and r>1
    count = 0
    for a,b,c,d in product(range(q), repeat=4):
        if (a*d-b*c)%q!=1 or any(t%r for t in (a-1,b,c,d-1)):
            continue
        v = pow(a,-1,q)
        g = product2((1,0,-c*v,1),(a,b,c,d),q)
        assert product2(g,(1,-b*v,0,1),q)==(a,0,0,v)
        count += 1
    assert count==(q//r)**3
    print("modulus",q,"reduction",r,"kernel",count)


def check_orders(n):
    # Count naturally labelled strict partial orders using their unique edge sets.
    edges = tuple(combinations(range(n),2))
    count = 0
    for subset in range(1<<len(edges)):
        rows = [0]*n
        for i,(a,b) in enumerate(edges):
            if subset & (1<<i):
                rows[a] |= 1<<b
        if any(rows[a] & (1<<b) and rows[b] & ~rows[a] for a,b in edges):
            continue
        d = [bin(row).count('1') for row in rows]
        b = [sum((row>>i)&1 for row in rows) for i in range(n)]
        def variation(v):
            return sum(abs(v[i]-v[j]) for i,j in edges)
        assert (n+1)*sum(d)<=2*variation(d)+variation(b)
        if sum(d)==len(edges):
            assert (n+1)*sum(d)==3*variation(d)
        count += 1
    return count


def check_projection():
    # A primitive sign class at 7 has 24 possible values. Use columns of
    # squared counting norm two with disjoint supports. P2 is twice P.
    def label(u,v):
        return min((u%7,v%7),(-u%7,-v%7))
    X = sorted({label(*x) for x in product(range(7), repeat=2) if any(x)})
    n = len(X)
    assert n==24
    perms = [[X.index(y) for y in (step(u,v) for u,v in X)]
             for step in (lambda u,v:label(u,2*u+v),
                          lambda u,v:label(v,u+2*v),
                          lambda u,v:label(v,2*v-u))]
    for k in range(1,6):
        def P2(i,j):
            if max(i,j)>=2*k or i//2!=j//2:
                return 0
            return 1 if i==j else -1
        for s in perms:
            assert sorted(s)==list(range(n))
            delta = sum((P2(s[i],s[j])-P2(i,j))**2
                        for i,j in product(range(n), repeat=2))
            # Hilbert-Schmidt leakage, multiplied by eight.
            leak = 0
            for j in range(k):
                v = [(t==2*j)-(t==2*j+1) for t in s]
                leak += sum((2*v[i]-sum(P2(i,t)*v[t] for t in range(n)))**2
                            for i in range(n))
            assert delta==leak
    print("projection identity at 7, all three branches, ranks 1 through 5")


if __name__=="__main__":
    check_projection()
    for p in (3,5,7,11,13):
        for j in (1,2,3):
            check_shears(p,j)
    for q,r in ((9,3),(25,5),(27,3),(27,9)):
        check_kernel(q,r)
    counts = [check_orders(n) for n in range(2,7)]
    assert sum(counts)==5230
    print("naturally labelled strict orders, n = 2 through 6",counts)
