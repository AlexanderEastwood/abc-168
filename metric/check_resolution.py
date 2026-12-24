"""Linked signed directions from ABC requests, with rational spin parameters."""
from collections import Counter
from itertools import product
from math import prod
from fractions import Fraction as F


def controls(rows):
    # Labels: pairs modulo 3 up to sign, and orientation bit.
    lines = [(1,0),(1,1),(1,2),(0,1)]
    moves = {}
    for i,(u,v) in enumerate(lines):
        for j,(a,b) in enumerate([(u,2*u+v),(v,u+2*v),(v,2*v-u)]):
            moves[i,j] = 3 if a%3 == 0 else a*b%3
    root = ((0,0),)*len(rows)
    todo, seen = [root], {root}
    while todo:
        x = todo.pop()
        for j,h in product(range(3),range(max(rows).bit_length())):
            y = tuple((moves[i,j],p^(j==1)) if row >> h & 1 else (i,p)
                      for (i,p),row in zip(x,rows))
            if y not in seen:
                seen.add(y)
                todo.append(y)
    tetra = [v for v in product([-1,1],repeat=3) if prod(v) == 1]
    return [tuple(tuple((1-2*p)*x for x in tetra[i]) for i,p in t) for t in seen]


def words(rows):
    return len({tuple(bin(w&u).count("1")%2 for u in rows)
                for w in range(1<<max(rows,default=0).bit_length())})


def main():
    cases = [(1,),(1,2),(1,2,4),(1,2,3),(1,2,4,7)]
    normals = [(0,0,0),(1,0,0),(1,1,0),(1,1,1),(1,2,3)]
    for rows in cases:
        tuples = controls(rows)
        r, W = len(rows), words(rows)
        N = 4**r*W
        assert len(tuples)==N
        D = sum(3**len(sub)*words(sub) for sub in (
            [row for row,b in zip(rows,flags) if b] for flags in product([0,1],repeat=r)))
        counts, sizes = [1,4**r,3**r*W,D,N], [N,W,2**r,W,1]
        exact = [1,N,N,D,N]
        for v,d,m,e in zip(normals,counts,sizes,exact):
            def project(t):
                return tuple(v[i-2]*t[i-1]-v[i-1]*t[i-2] for i in range(3))
            def ratio(t):
                # s=1/16, c=1/4, d_t=(v cross t)/(64+v dot t) for raw signs t.
                denom = 64+sum(x*y for x,y in zip(v,t))
                return tuple(F(x,denom) for x in project(t))
            P = {t:project(t) for t in product([1,-1],repeat=3)}
            R = {t:ratio(t) for t in P}
            hist = Counter(tuple(P[t] for t in T) for T in tuples)
            assert (len(hist),max(hist.values())) == (d,m)
            assert len({tuple(R[t] for t in T) for T in tuples}) == e
            if v == (1,1,1):
                want = Counter()
                for flags in product([0,1],repeat=r):
                    sub = [x for x,f in zip(rows,flags) if f]
                    want[W//words(sub)] += 3**len(sub)*words(sub)
                assert Counter(hist.values()) == want
        print(rows, "first order", counts, "largest classes", sizes, "exact", exact)


if __name__ == "__main__":
    main()
