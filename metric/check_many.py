"""Finite tests for GHZ communication and pair budgets. No third-party imports."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt, prod

if not __debug__:
    raise RuntimeError("Run without optimization.")


def star(n, d):
    # Group independent edge indices by all n-2 relative differences.
    table = {}
    for row in product(range(d), repeat=n-1):
        t = tuple((v-row[0]) % d for v in row[1:])
        out = (row[0],row[0]) + tuple((v-u) % d for v,u in zip(row[1:],t))
        table.setdefault(t, []).append(out)
    assert len(table) == d**(n-2)
    assert all(rows == [(i,)*n for i in range(d)] for rows in table.values())
    assert sum(Q(len(rows),d**(n-1))**2 for rows in table.values()) == Q(1,d**(n-2))


def cycle(n):
    # Two-digit unit vectors with equal norm in base 2n.
    pairs = list(product(range(7), (1,2*n)))
    rows = [tuple(x+i*v for i in range(n)) for x,v in pairs]
    maps = [{(row[i],row[(i+1) % n]): label for label,row in enumerate(rows)}
            for i in range(n)]
    assert all(len(m) == len(rows) == len(set(m.values())) for m in maps)
    # Sparse enumeration of every surviving cycle, including possible false matches.
    paths = [(a,b,(label,)) for (a,b),label in maps[0].items()]
    for m in maps[1:]:
        paths = [(first,b,labels+(label,)) for first,end,labels in paths
                 for (a,b),label in m.items() if a == end]
    surviving = sorted(labels for a,b,labels in paths if a == b)
    assert surviving == [(label,)*n for label in range(len(rows))]


def interactive(n):
    # Independent normalized edge states (3|00> + 4|11>)/5 around a cycle.
    # At each vertex apply a diagonal sign depending on earlier messages,
    # then H tensor H. Measure one local bit and retain the other as output.
    strings = list(product((0,1),repeat=n))
    edge = [prod(3+x for x in row) for row in strings]
    M = Q(7,5)**(2*n)  # product of squared sums of Schmidt coefficients
    denom = (4*25)**n
    q = Q(1,2**n)  # uniformly random consecutive messages on either product input
    total = overlap = Q(0)
    for t in strings:
        # Each local phase is computable from the two incident bits and the
        # already reported transcript. Inputs at vertex i are row[i-1], row[i].
        signs = [(-1)**sum(t[i]*row[i-1]+(1+sum(t[:i]))*row[i-1]*row[i]
                           for i in range(n)) for row in strings]
        amps = [sum(w*s*(-1)**sum(x*y for x,y in zip(row,out))
                    for w,s,row in zip(edge,signs,strings)) for out in strings]
        p = Q(sum(z*z for z in amps),denom)
        g = Q((amps[0]+amps[-1])**2,2*denom)
        for z in (amps[0],amps[-1]):
            assert Q(z*z,denom)**2 <= Q(1,4**n)  # quantum Finner
            assert Q(z*z,denom) <= M/4**n  # weighted product comparison
        assert (2*g)**(n-1) <= M*q*p**(n-2)
        if n >= 4:
            assert (2*g)**(n-2) <= q*p**(n-4)
        else:
            assert 2*g*g <= q
        total += p
        overlap += g
    assert total == 1
    assert (2*overlap)**(n-1) <= M


def capacities():
    count = 0
    for n in range(3,10):
        for b in range(1,49):
            for s in range(b+1):
                count += 1
                r = b-s
                if r:
                    d = max(2,1+isqrt((r-1)//2))
                    B = 2**(d+2)
                    L = (n*B)**d
                    assert L*B**d >= 2**r*d*B**2
                    m = n*L
                    assert 2**r <= m*m <= 2**(r+16*d+10)
                else:
                    m = 1
                dim = m**n * 2**((n-1)*s)
                p = Q(2**r,m**n)
                assert p*2**((n-1)*b) <= dim
                assert p*p*2**((n-2)*b) <= 2**((n-2)*s)
                assert dim*p == 2**((n-1)*s+r)
                if not r:
                    assert p == 1
    print(count, "explicit split budgets for 3 to 9 stations and 1 to 48 bits.")


for n in range(3,8):
    star(n,3)
    cycle(n)
print("Three-valued star corrections and sparse cycle filters verified at 3 to 7 stations.")
for n in range(3,6):
    interactive(n)
print("All 56 adaptive branches checked exactly for 3, 4 and 5 stations.")
capacities()


def imperfect():
    for m in range(1,12):
        rows = [((x,y),((z-y)%m,y),(x,(z-x)%m))
                for x,y,z in product(range(m),repeat=3)]
        matching = sum(a == b == c for a,b,c in rows)
        assert matching == m*m and Q(matching**2,m**5) == Q(1,m)
    count = 0
    for b in range(1,13):
        for f in range(b+1):
            h = b-f
            for c in range(b+1):
                for l2 in range(max(0,b-2*f-c),2*b+1):
                    # Double all capacities and exponents to avoid fractions.
                    l = min(l2,h)
                    s = min(c,h-l)
                    u = 2*(h-l-s)
                    v = f-u//2
                    assert v >= 0 and s+l+u+v == b
                    assert 2*v+u == 2*f
                    for x,y,z in ((1,1,1),(3,4,5),(2,5,7),(1,4,4)):
                        per = x+y+z
                        lower = max(per*h,2*(x+y)*h-(x+y-z)*l2,
                                    per*(2*h-l2)-2*z*c)
                        assert lower == 2*s*(x+y)+per*(l+u)
                        count += 1
    print(count, "weighted three-station comparisons with variable accepted overlap.")


imperfect()
