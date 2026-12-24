"""Exact contact coefficients, Jacobian and alarm weights."""
from fractions import Fraction as Q
from itertools import permutations
from math import factorial

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

L = Q(3,2)
theta = (Q(198,157), Q(5943,314), Q(144,157), Q(-1944,157), Q(837,314))

def binom(alpha, j):
    coeff = Q(1)
    for n in range(j):
        coeff = coeff*(alpha-n)/(n+1)
    return coeff

def rational_power(n, j):
    # coefficient of u^j in (1+u)^n/(1+L+u)
    return sum(binom(n, i)*(-1)**(j-i)/(1+L)**(j-i+1) for i in range(j+1))

def row(j):
    return (-Q(j==0,2), rational_power(2,j), Q(3,2)*binom(Q(1,2),j),
            binom(Q(3,2),j), rational_power(3,j))

def product(seq):
    t = Q(1)
    for u in seq:
        t *= u
    return t

def determinant(mat):
    n = len(mat)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
               *product(mat[i][p[i]] for i in range(n)) for p in permutations(range(n)))

assert 1-theta[0]/2+theta[2] == Q(202,157)
out = [3*int(j<=1)+sum(x*y for x,y in zip(theta,row(j))) for j in range(6)]
assert out == [0]*5+[Q(567,12560)], out
assert determinant([row(j) for j in range(5)]) == -Q(471,3200000)
print("PASS regular base point, contact of order five and invertible five-by-five Jacobian")

def multiply(p, q):
    result = [Q(0)]*(len(p)+len(q)-1)
    for i,u in enumerate(p):
        for j,v in enumerate(q):
            result[i+j] += u*v
    return result

nodes = [Q(i,6) for i in range(7)]
weights = []
for i,t in enumerate(nodes):
    p = [Q(1)]
    for j,y in enumerate(nodes):
        if i != j:
            p = multiply(p, [-y/(t-y),1/(t-y)])
    weights.append([factorial(k)*v for k,v in enumerate(p)])
for j in range(7):
    for k in range(7):
        assert sum(w[j]*x**k for x,w in zip(nodes,weights)) == factorial(j)*int(j==k)
assert sum(abs(w[6]) for w in weights) == 2**6*6**6
print("PASS 49 interpolation identities and sixth-derivative noise amplification")
