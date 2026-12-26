"""Exact sparse kernels and integer rank certificates. Standard library, Python 3.9+."""
if not __debug__:
    raise RuntimeError("Enable assertions")
from math import gcd
from itertools import product


def rank(matrix):
    """Integer elimination over Q, removing common factors after each step."""
    pivots = {}
    for row in matrix:
        a = row[:]
        for j in range(len(a)):
            x = a[j]
            if x == 0:
                continue
            if j not in pivots:
                pivots[j] = a
                break
            p = pivots[j]
            y = p[j]
            h = gcd(x, y)
            x, y = x//h, y//h
            a = [y*i-x*k for i, k in zip(a,p)]
            h = gcd(*a)
            if not h:
                break
            if h > 1:
                a = [z//h for z in a]
    return len(pivots)


def kernel(p, d, lag):
    """Values at all displacements with x+d*y in {0, +/- p*lag}."""
    n = p**3
    f = {n*y+(t-d*y)%n: w
         for t, w in [(0,2),(p*lag,-1),(-p*lag,-1)]
         for y in range(n)}
    assert len(f) == 3*n and sum(f.values()) == 0
    return f


def dot(f, g):
    find = g.get
    return sum(v*find(z,0) for z,v in f.items())


def run(p):
    n, m = p**3, (p-1)//2
    lags = [(b,j) for b in range(1,m+1) for j in range(p)]
    assert sorted(min(b+p*j,p*p-b-p*j) for b,j in lags)==[
        k for k in range(1,(p*p+1)//2) if k%p]
    keys = [(ell,b,j) for ell in range(p) for b,j in lags]
    forms = [kernel(p,p*p*ell,b+p*j) for ell,b,j in keys]
    gram = [[0]*len(keys) for _ in keys]
    for i,(ell,b,j) in enumerate(keys):
        for t in range(i+1):
            r,a,k = keys[t]
            z = dot(forms[t],forms[i])
            gram[i][t] = gram[t][i] = z
            if ell==r:
                assert z == n*(4+2*((b,j)==(a,k)))
            else:
                assert z == p*p*(4+2*(a==b))
    # Representative cross-block pairs of determinant valuation 0 or 1.
    for d in (1,p):
        for b,j in lags:
            f = kernel(p,d,b+p*j)
            assert all(dot(f,g)==0 for g in forms[:len(lags)])
    # Check the kernel identities directly at every displacement, zero included.
    sums = {}
    for key, f in zip(keys,forms):
        ell,b,j = key
        a = sums.setdefault((ell,b), {})
        for z,w in f.items():
            a[z] = a.get(z,0)+w
    for ell,b in product(range(1,p),range(2,m+1)):
        ss = [sums[ell,b],sums[ell,1],sums[0,b],sums[0,1]]
        for z in set().union(*ss):
            assert ss[0].get(z,0)-ss[1].get(z,0)==ss[2].get(z,0)-ss[3].get(z,0)
    keep = [i for i,(ell,b,j) in enumerate(keys) if not(ell>0 and b>1 and j==p-1)]
    sub = [[gram[i][j] for i in keep] for j in keep]
    r = rank(gram)
    assert rank(sub)==len(keep)==r==len(keys)-(p-1)*(m-1)
    blocks = p*p+p
    assert blocks*r==(p**3+p*p)*p*m-(p*p+p)*(p-1)*(m-1)
    print(f"p={p} N={n} block_size={len(keys)} rank={r} retained_rank={len(keep)} "
          f"blocks={blocks} total={blocks*len(keys)} dependencies={blocks*(len(keys)-r)} "
          f"total_rank={blocks*r}")


if __name__=="__main__":
    for prime in (3,5,7):
        run(prime)
