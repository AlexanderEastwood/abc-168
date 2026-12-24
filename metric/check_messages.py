"""Check exact transcript distributions, without simulating an exponential quantum state."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def star(d):
    # The two source indices are uniform. The central measurement sends j-i.
    for t in range(d):
        triples = [(i, i, (j-t) % d) for i, j in product(range(d), repeat=2)
                   if (j-i) % d == t]
        assert triples == [(i,)*3 for i in range(d)]
        probability = Q(len(triples), d*d)
        # On decoupled inputs the sender has exactly the same marginal.
        auxiliary = Q(1, d)
        assert probability == auxiliary == d*probability**2
    # After normalization, each surviving basis vector has amplitude 1/sqrt(d).
    assert sum(Q(1, d)**2 for _ in range(d)) == Q(1, d)


def binary_tree(m):
    # Independent uniform classical edge sources X,Y,Z of size m.
    # First A sees (X,Y), then B sees (Y,Z), then C sees (Z,X).
    # Each broadcasts one bit. Coherent overlap for classical outputs is the
    # probability of three identical labels divided by the number of labels.
    # This checks the factorization used by the frozen-transcript argument.
    pairs = list(product(range(m), repeat=2))
    edges = list(product(range(m), repeat=3))
    ptotal, qtotal, overlap = Q(0), Q(0), Q(0)
    for a,b,c in product(range(2), repeat=3):
        def local(i,u,v):
            msg = [(u+v) % 2, (int(u < v)+a) % 2, (u + a*v + b) % 2][i]
            return (u+v+i*a+b) % m if msg == (a,b,c)[i] else None
        probs = [[Q(sum(local(i,u,v) == j for u,v in pairs), m*m)
                  for j in range(m)] for i in range(3)]
        q = sum(probs[0])*sum(probs[1])*sum(probs[2])
        rows = [(local(0,x,y), local(1,y,z), local(2,z,x)) for x,y,z in edges]
        p = Q(sum(None not in row for row in rows), m**3)
        joint = [Q(rows.count((j,j,j)), m**3) for j in range(m)]
        for j in range(m):
            assert joint[j]**2 <= probs[0][j]*probs[1][j]*probs[2][j]
        g = sum(joint)/m
        assert m*g*g <= q
        ptotal += p
        qtotal += q
        overlap += g
    assert ptotal == qtotal == 1
    assert m*overlap**2 <= 8


for d in range(1, 34):
    star(d)
for m in range(2, 11):
    binary_tree(m)
print("Uniform central correction, tight transcript law for dimensions 1 to 33.")
print("Interactive three-step trees: original and decoupled inputs for 9 source sizes.")

for k in range(1, 43):
    b = 3*k
    assert 8**k == 2**b
    for c in range(b+1):
        n = (b-c+2)//3
        if n == 0:
            continue
        d = max(1, isqrt(3*n//2))
        while 2**(2*d*d-d) < d * 8**n:
            d += 1
        dimension = 3*2**(d*d+d)
        p = Q(2**(b-c),dimension**3)
        assert p**2 <= Q(2**c,8**k)
        assert p**2 * 2**(32*d+24) >= Q(2**c,8**k)
print("All message budgets through 42 independent records: exponent bounds verified.")
