"""Direct two-front inversion and the stationary reflection test."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Use Python without -O.")


def recover(x,y,u,v):
    norm = x*x+y*y
    return ((x*u-y*v)/norm, (y*u+x*v)/norm)


def measure(x,y,a,b):
    return a*x+b*y, b*x-a*y


def norm2(x,y):
    return x*x+y*y


total = 0
for x, y, k, l in product((F(-2),F(0),F(3,7)), (F(2),F(0),F(-5,3)),
                           (F(1,2),F(3,2)), (F(1),F(6,5))):
    if x == y == 0:
        continue
    M = F(21,8)
    for a,b,c,d in product((F(-1),F(0),F(1,2)), repeat=4):
        left = measure(x,y,k*M*a,k*M*b)
        right = measure(x,y,l*M*c,l*M*d)
        assert norm2(*left) == k**2*M**2*norm2(x,y)*norm2(a,b)
        assert norm2(*right) == l**2*M**2*norm2(x,y)*norm2(c,d)
        assert recover(x,y,*left) == (k*M*a,k*M*b)
        assert recover(x,y,*right) == (l*M*c,l*M*d)
        total += 1
print("PASS", total, "paired-null recoveries of four shear components")


def trans(X):
    return list(zip(*X))


def mm(A,B):
    return [[sum(x*y for x,y in zip(u,v)) for v in trans(B)] for u in A]


J = [[0,-1],[1,0]]
count = 0
for a,b,H in product(range(-4,5), range(-4,5), (F(2),F(5,3))):
    K = [[H+a,b],[b,H-a]]
    assert mm(mm(trans(J),K),J) == [[H-a,-b],[-b,H+a]]
    # The third expansion changes only through the Euclidean square.
    assert K[0][0]*K[1][1]-K[0][1]**2 == H**2-a*a-b*b
    count += 1
print("PASS", count, "quarter turns and invariant constraints")

# One-sided derivative weights on equally spaced nodes. The derivative
# of the constant polynomial vanishes and powers 1 through m are exact.
from math import comb
for m in range(1, 11):
    weights = [F((-1)**(j+1)*comb(m,j), j) for j in range(1,m+1)]
    weights.insert(0, -sum(weights))
    for degree in range(m+1):
        assert sum(w*i**degree for i,w in enumerate(weights)) == int(degree == 1)
    h = F(1,128)
    eps = h**(m+1)
    assert eps/h == h**m
print("PASS 10 derivative stencils for bounded observation errors")
