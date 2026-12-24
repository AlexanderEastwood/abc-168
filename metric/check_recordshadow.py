"""Exact wave and tidal identities. No dependencies beyond the standard library."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from random import Random


def rank(rows):
    a = [list(map(Q, r)) for r in rows]
    k = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(k, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[pivot], a[k] = a[k], a[pivot]
        for i in range(k+1, len(a)):
            c = a[i][j]/a[k][j]
            a[i] = [u-c*v for u,v in zip(a[i], a[k])]
        k += 1
    return k


def moment(a,b,c):
    # Sphere average of x^a y^b z^c. Double factorial form.
    def odd(n):
        if not n:
            return 1
        return factorial(2*n)//(2**n*factorial(n))
    if any(v % 2 for v in [a,b,c]):
        return Q(0)
    i,j,k = a//2,b//2,c//2
    return Q(odd(i)*odd(j)*odd(k), odd(i+j+k+1))


def sphere():
    rays = []
    for i,j in product(range(-3,4), repeat=2):
        d = 1+i*i+j*j
        ray = [Q(1), Q(2*i,d), Q(2*j,d), Q(2-d,d)]
        assert sum(z*z for z in ray[1:]) == 1
        rays.append([u*v for u in ray for v in ray])
    assert rank(rays) == 9
    print("Null dyads span all nine trace-free directions")
    for m in range(1, 6):
        # Reduce modulo x^2+y^2+z^2=1 to z-degree at most one.
        basis = [(a,b,c) for a,b,c in product(range(m+1),range(m+1),range(2))
                 if a+b+c <= m]
        block = [[moment(a+i,b+j,c+k) for i,j,k in basis] for a,b,c in basis]
        assert rank(block) == len(basis) == (m+1)**2
    print("Angular Gram ranks for station orders 1 through 5: 4 9 16 25 36")


def ricci(a, dot, h):
    g = [-1,1,1,1]
    box = sum(g[i]*h[i][i] for i in range(4))
    return [[-2*h[i][j]/a+4*dot**2*(i==j==0)/a**2
             - g[i]*(i==j)*(box/a-dot**2/a**2) for i in range(4)] for j in range(4)]


def compare():
    rng = Random(43)
    tides = []
    for _ in range(100):
        a = Q(rng.randrange(1,17), 3)
        dot = Q(rng.randrange(1,13), 2)
        zero = [[0]*4 for _ in range(4)]
        h = [row[:] for row in zero]
        for i in range(4):
            for j in range(max(i,1),4):
                h[i][j] = h[j][i] = Q(rng.randint(-12,12),5)
        h[0][0] = sum(h[i][i] for i in range(1,4))
        base = ricci(a,dot,zero)
        other = ricci(a,dot,h)
        assert base[0][0] == 3*dot**2/a**2
        assert all(base[i][i] == dot**2/a**2 for i in range(1,4))
        assert other[0][0] == sum(other[i][i] for i in range(1,4))
        delta = [[other[i][j]-base[i][j] for j in range(4)] for i in range(4)]
        assert all(delta[i][j] == -2*h[i][j]/a for i,j in product(range(4),repeat=2))
        tides.append([(delta[0][0]*(i==j)-delta[i][j])/(2*a*a)
                      for i,j in product(range(1,4),repeat=2)])
    assert rank(tides) == 6
    base = ricci(Q(1), Q(1), zero)
    other = ricci(Q(1), Q(1), base)
    for matrix, sign in ((base, 1), (other, -1)):
        for i,j in product(range(1,4), repeat=2):
            assert ((i==j)*matrix[0][0]-matrix[i][j])/2 == sign*(i==j)
    print("100 exact Ricci comparisons, tidal rank six and both marble worlds")


if __name__ == "__main__":
    sphere()
    compare()
