"""Maxwell cross stresses and derived detector drives at exact rational frames."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_gravity import (A, B, J, C, D, px, x, y, wi, scale, add, mul,
                            transpose, test_exact_acceleration, bases, lh)

g = [[0,-1,0,0],[-1,0,0,0],[0,0,1,0],[0,0,0,1]]
indices = range(4)


def dot(a,b):
    return sum(a[i]*g[i][j]*b[j] for i,j in product(indices,repeat=2))


def lin(*terms):
    return [sum(c*x[i] for c,x in terms) for i in indices]


def lower(a):
    return [sum(c*v for c,v in zip(row,a)) for row in g]


def outer(a,b):
    return [[x*y for y in b] for x in a]


def wedge(a,b):
    return add(outer(a,b),scale(-1,outer(b,a)))


def flux(a,b):
    return sum(x*y for u,v in zip(a,b) for x,y in zip(u,v))


def test(s):
    s = Q(s)
    z = -s*s
    v = [0,1,0,0]
    k = [1,(1-z)/2,1,0]
    T = lin((1/s,k))
    E,Y,N = [0,1,1,0],[0,0,0,1],lin((1,T),(-s,v))
    legs = [E,Y,N]
    assert dot(T,T) == -1 and all(dot(k,q) == 0 for q in legs)
    assert [[dot(a,b) for a in legs] for b in legs] == [
        [1,0,0],[0,1,0],[0,0,1]]
    n = [Q(2,3),Q(-1,3),Q(2,3)]
    L = add(bases[0],*(scale(a,b) for a,b in zip(n,lh)))
    channels = [(Y,N,N,A,px), (Y,N,lin((-1,E)),B,scale(1/s,mul(transpose(L),wi,C))),
                (E,N,lin((-1,Y)),J,scale(1/s,mul(transpose(L),wi,D)))]
    for axis,a,b,H,expected in channels:
        plus = lin((Q(1,2),k),(s/2,axis))
        minus = lin((Q(1,2),k),(-s/2,axis))
        assert dot(plus,plus) == dot(minus,minus) == dot(plus,a) == dot(minus,b) == 0
        f = wedge(lower(plus),lower(a))
        q = wedge(lower(minus),lower(b))
        # Mixed Maxwell stress, retaining the minus from i squared.
        Tmix = add(scale(-1,mul(f,g,transpose(q))),scale(-1,mul(q,g,transpose(f))),
                   scale(flux(f,mul(g,q,g))/2,g))
        S = mul(transpose(legs),H,legs)  # upper indices
        assert Tmix == scale(z/2,mul(g,S,g))
        assert flux(S,g) == 0 and flux(S,Tmix) == z
        assert mul([lower(k)],S) == [[0]*4]
        # Linear metric variation of sqrt(-g) F^{mu nu}, one color at a time.
        coeff = [[Q(0)]*12 for _ in indices]
        for j,color in [(2,C),(3,D)]:
            m = [[int(i==j and r==0)-int(i==0 and r==j) for r in indices]
                 for i in indices]
            delta = scale(-1,add(mul(S,m,g),mul(g,m,S)))
            factors = mul([lower(k)],delta)[0]
            coeff = add(coeff,outer(factors,[e[0] for e in color]))
        operators = [add(L,scale(-1,x)),scale(0,L),x,y]
        drive = add(*(mul(transpose(op),wi,transpose([a])) for op,a in zip(operators,coeff)))
        assert drive == expected
    test_exact_acceleration(Q(1),s,n)


if __name__ == '__main__':
    for speed in [Q(5,2),8,16]:
        test(speed)
    print("Nine Maxwell pairs: null, transverse, trace-free mixed stress and normalization pass")
    print("Induced drives match the three gravitational channels at s=5/2,8,16")
    print("Setting inverse and curvature response agree at the same frames")
    print("PASS")
