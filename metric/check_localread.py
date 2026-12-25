"""Exact Gram and local gate identities. Only the standard library is used."""
from fractions import Fraction as F
from itertools import product

# A pair (a,b) represents a+b*alpha where alpha^2=1/8.
def alpha_power(j):
    u = F(1, 8**(j//2))
    return (0,u) if j%2 else (u,0)

def mul(y,z):
    a,b = y
    c,d = z
    return a*c+F(1,8)*b*d, a*d+b*c

def inner(dual,cut):
    out = [0,0]
    for k,v in dual.items():
        x,y = mul(v, alpha_power(abs(k-cut)))
        out[0] += x
        out[1] += y
    return tuple(out)

tested = 0
for n in range(1,33):
    dual = []
    for j in range(n+1):
        v = {j:(F(8 if j in (0,n) else 9,7),0)}
        for l in (j-1,j+1):
            if 0 <= l <= n:
                v[l] = (0,F(-8,7))
        dual.append(v)
        for k in range(n+1):
            assert inner(v,k) == (int(j==k),0)

    for j,k in product(range(n),range(n+1)):
        # The prefix cut is clamped to the window's endpoints.
        left,right = max(0,j-1), min(n,j+2)
        assert right-left <= 3
        localcut = max(left,min(k,right))
        for l in (j,j+1):
            assert all(left <= a <= right for a in dual[l])
            assert inner(dual[l],localcut) == (int(k==l),0)
            if k==l:
                assert k==localcut
        tested += 1
print("Dual basis and three-cell window actions, prefix tests",tested)

# The first n dual-coordinate rows give a triangular minor of velocities.
for n in range(1,33):
    c = [F(1,j+1) for j in range(n+1)]
    for j in range(n):
        v = {j:-c[j+1], j+1:c[j]}
        assert v[j] != 0 and not any(k < j for k in v)
        assert sum(c[k]*x for k,x in v.items()) == 0
print("Independent tangent velocities at positive coordinates, lengths 1 to 32")

# Direction permutations for A,B,C commute with relabeling the
# conditioned local prefix, verified on all three-cell label tuples.
def direction(x,y):
    return y*pow(x,-1,7)%7 if x%7 else 7

labels = [(1,y) for y in range(7)]+[(0,1)]
moves = [lambda u,v:(u,2*u+v),lambda u,v:(v,u+2*v),lambda u,v:(v,2*v-u)]
count = 0
for move in moves:
    perm = [direction(*move(*x)) for x in labels]
    assert sorted(perm) == list(range(8))
    # 8 is a marker for the invariant uniform superposition.
    perm.append(8)
    for x in product(range(8),repeat=3):
        for support in [(0,), (1,), (2,), (0,2), (0,1,2)]:
            def apply(y):
                return tuple(perm[z] if j in support else z for j,z in enumerate(y))
            for cut in range(4):
                def prefix(y):
                    return y[:cut]+(8,)*(3-cut)
                assert apply(prefix(x)) == prefix(apply(x))
                count += 1
print("Direction permutations and local prefix covariance",count)

# Three-cell generator strength and the finite propagation constant.
from math import factorial, comb
assert (1-F(7,8)**4)/(1-F(9,64)**2) < F(4,9)
assert 1/(1-F(9,64)**2) < 4
for n in range(8,129):
    k=n//2
    D=[min(k,max(3,j))-3 for j in range(n+1)]
    for i in range(n+1):
        for j in range(max(0,i-3),min(n,i+3)+1):
            assert abs(D[i]-D[j]) <= abs(i-j)
            if D[i]!=D[j]:
                assert 1<=i<=k+2 and 1<=j<=k+2
    tail=sum(comb(n,j)*7**j for j in range(k+3))
    assert tail <= 2**n*8**(k+2)
for d in range(1,513):
    k=(d-1)//4
    assert 4*k<d<=4*(k+1)
for B in range(33):
    for k in range(max(1,12*B),max(1,12*B)+64):
        assert (4*B)**k<=factorial(k)
print("Strength overlaps, distance bands and finite propagation tails verified")
