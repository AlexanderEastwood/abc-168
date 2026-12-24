"""Symbolic proof checks in the polynomial ring over the integers."""
from itertools import combinations, permutations
from math import prod


class Poly(dict):
    # Key: sorted tuple of variable IDs. The empty tuple is a constant.
    def __init__(self, val):
        super().__init__(val if isinstance(val, dict) else {():val} if val else {})

    def __add__(self, other):
        out = Poly(self)
        for m, c in Poly(other).items():
            out[m] = out.get(m, 0)+c
            if not out[m]:
                del out[m]
        return out

    def __neg__(self):
        return Poly({m:-c for m,c in self.items()})

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        out = Poly(0)
        for m,c in self.items():
            for n,d in Poly(other).items():
                k = tuple(sorted(m+n))
                out[k] = out.get(k,0)+c*d
                if not out[k]:
                    del out[k]
        return out

    __radd__ = __add__
    __rmul__ = __mul__


def sign(p):
    return (-1)**sum(i>j for i,j in combinations(p,2))


def det(M):
    return sum(sign(p)*prod(M[i][j] for i,j in enumerate(p))
               for p in permutations(range(len(M))))


def pentad(g):
    return sum(sign(p)*prod(g[i,j] for i,j in zip(p,p[1:]+p[:1]))
               for p in permutations(range(5)) if p[0]==0 and p[1]<p[-1])


def identities():
    g = {}
    for k,(i,j) in enumerate(combinations(range(5),2)):
        g[i,j]=g[j,i]=Poly({(k,):1})
    P=pentad(g)
    assert len(P)==12
    def d(ijk,a):
        return sum(((i==a)-(j==a))*g[i,j]*g[k,4]
                   for i,j,k in (ijk,ijk[1:]+ijk[:1],ijk[2:]+ijk[:2]))
    D=[[d(c,j) for j in range(3)] for c in combinations(range(4),3) if 0 in c]
    assert det(D)==-g[0,4]*P

    def pf(index,pair):
        i,j,k,l=index
        def B(x,y):
            return ((x in pair)-(y in pair))*g[x,y]
        return B(i,j)*B(k,l)-B(i,k)*B(j,l)+B(i,l)*B(j,k)
    M=[[pf(c,pair) for pair in combinations(range(4),2)]
       for c in combinations(range(5),4)]
    assert all(not sum(row) for row in M)
    assert det([row[:-1] for row in M])==-P*P
    print("10 indeterminates, 12 cycles: triangle and Pfaffian determinants match")


def two_speeds():
    t,h=Poly({(0,):1}),Poly({(1,):1})
    v=[(t,1,1,1),(h,-1,1,-1),(t,1,-1,-1),(t,-1,-1,-1),(t,1,1,-1)]
    g={(i,j):-u[0]*w[0]+sum(a*b for a,b in zip(u[1:],w[1:]))
       for i,u in enumerate(v) for j,w in enumerate(v) if i!=j}
    assert [det(rows) for rows in combinations(v,4)]==[8*t,-4*(h+t),-8*t,8*t,4*(h-t)]
    assert pentad(g)==16*t*t*(t*t-h*h)
    print("AABC: all four-row determinants and cyclic polynomial in two time components")


if __name__=="__main__":
    identities()
    two_speeds()
