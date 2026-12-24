"""Exact series and finite matrix checks for identical parallel detectors."""
from fractions import Fraction as F
from itertools import product
from math import factorial


def add(*rows):
    return tuple(sum(row) for row in zip(*rows))


def scale(t, row):
    return tuple(t*x for x in row)


def mul(x, y):
    return tuple(sum(x[j]*y[i-j] for j in range(i+1)) for i in range(7))


def shift(x, j):
    return ((F(0),)*j + x)[:7]


def expo(t):
    return tuple(F(t)**j / factorial(j) for j in range(7))


def series(m, sign):
    # Unnormalized P+iQ. Each list is a polynomial through degree 6 in a.
    first, last = 0, (1 << m)-1
    flips = [1 << j for j in range(m)]
    P = {first:expo(-F(m,2)),last:scale(sign,expo(F(m,2)))}
    Q = {}
    for key,row in P.items():
        for f in flips:
            h = key ^ f
            q = scale(F(1 if key else -1,2*(m-1)),shift(row,2))
            Q[h] = add(Q[h],q) if h in Q else q

    def eig(i):
        return m-2*bin(i).count('1')

    def moment(k):
        return add(*(mul(mul(w,w),expo(k*eig(i))) for row in (P,Q)
                     for i,w in row.items()))

    # Complex expectation of exp(i a^3 X_m) exp(a Z_m) through a^6.
    # The imaginary terms do not enter the squared modulus through degree 6.
    cross = []
    for i,w in P.items():
        for f in flips:
            h = i ^ f
            cross.append(mul(mul(w,Q[h]),add(expo(eig(i)),scale(-1,expo(eig(h))))))
    x2 = sum(w[0]*P[i^f^g][0] for i,w in P.items() for f,g in product(flips,repeat=2)
             if (i^f^g) in P)
    rot = add(shift(add(*cross),3),shift(scale(-x2/2,expo(0)),6))
    overlap = add(moment(1),rot)
    c = scale(F(1,2),add(expo(m),expo(-m)))
    den = mul(moment(0),moment(2))
    diff = add(den,scale(-1,mul(mul(overlap,overlap),mul(c,c))))
    assert diff == (F(0),)*6 + (den[0]*F(m*m,m-1),)
    assert all(m*m-eig(f)**2 == 4*(m-1) for f in flips)


def cross_terms():
    for m in range(2,15):
        # Use the two extremes as basis. Count two-flip paths under X and Y.
        ends = [0,(1 << m)-1]
        for i,j in product(ends,repeat=2):
            x, y = 0, 0
            for a,b in product(range(m),repeat=2):
                h = j ^ (1 << a)
                if h ^ (1 << b) == i:
                    x += 1
                    y -= (1-2*((j>>a)&1))*(1-2*((h>>b)&1))
            assert (m-1)*x+y == (m*m if i==j else 0)
        for sign in (1,-1):
            series(m,sign)
    print("2 through 14 slots: both Pauli compressions, including cancellation at two")
    print("26 witnesses: squared excess coefficient m^2/(m-1) for delta = a^3")


def singular():
    count = 0
    for m,k in product(range(2,16),range(1,12)):
        q = F(k,k+1)**m
        c = (q+1/q)/2
        x = 1/(1+q*q)
        d = (1-x)/q**2+x*q**2
        assert d==1 and x*q**2/d==1-x
        assert (2*x-1)**2 == 1-1/c**2
        for j in range(11):
            h = F(j,10)*q+(1-F(j,10))/q
            # y is another admissible spectral point and v a probability.
            y, v = 1/q, F(3,7)
            mean = v*h+(1-v)*y
            d = v*h*h+(1-v)*y*y
            assert c*c*mean**2-d == (c*mean-1)**2 + v*(y-h)*(h-q)
            count += 1
    print(count,"spectral slack identities and pole populations")


if __name__ == "__main__":
    cross_terms()
    singular()
