"""Exact finite checks for curvecount.md. Run without -O."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import prod

if not __debug__:
    raise RuntimeError("Checks require assertions.")

weights = [3,17]
for _ in range(10):
    weights.append(6*weights[-1]-weights[-2])

# Disjoint alternating profiles with contact of maximal multiplicity.
# For u = log F and F1(0)=F2(0)=1, equal moments through k-2
# yield a zero of d of order k-1, hence order k-2 for d'.
for k in range(2,13):
    q = weights[:k]
    v = [F(1,prod(a-b for b in q if a != b)) for a in q]
    assert all(a*b < 0 for a,b in zip(v,v[1:]))
    moments = [sum(a*b**i for a,b in zip(v,q)) for i in range(k)]
    assert moments == [0]*(k-1)+[1]
    total = sum(a for a in v if a > 0)
    assert total == -sum(a for a in v if a < 0)
print("Maximal contact certificates for 2 through 12 alternating labels")

# A two-mode pair with two DISTINCT coincidences. At shared u=0 both
# sums are one. The ordering of means is reversed from both ends.
P = {3:F(1,2),99:F(1,2)}
Q = {17:F(99,100),577:F(1,100)}
assert sum(P.values()) == sum(Q.values()) == 1
assert min(P)<min(Q) and max(P)<max(Q)
assert sum(k*x for k,x in P.items()) > sum(k*x for k,x in Q.items())
print("Two disjoint two-label mixtures give two distinct coincidences")

def det(M):
    if len(M) == 1:
        return M[0][0]
    return sum((-1)**j * x * det([r[:j]+r[j+1:] for r in M[1:]])
               for j,x in enumerate(M[0]))

# Jacobian rows at fixed u, removing a common positive row factor.
# F' H' - F'' H evaluated at exp(y)=s, integer arithmetic.
def sensitivity(q,coeff):
    result = []
    for s in range(1,len(q)):
        d,e = [sum(c*p**n*s**p for p,c in zip(q,coeff)) for n in (1,2)]
        row = [(p*d-e)*s**p for p in q]
        result.append([z-row[0] for z in row[1:]])
    return det(result)

def sign(x):
    assert x
    return 1 if x > 0 else -1

for k in range(2,6):
    checked = {sign(sensitivity(weights[:k],c))
               for c in product((0,1),repeat=k) if any(c)}
    assert len(checked) == 1
    side = {sign(sensitivity(weights[:k-1]+[p],[1]*(k-1)+[0]))
            for p in (weights[k-1],weights[k-1]+1,weights[k])}
    assert side == checked
print("Fixed-list rank and orientation on interior and boundary profiles")

# Local parity count underlying the antipodal argument.
def alternating(seq):
    return all(abs(a)<abs(b) and a*b<0 for a,b in zip(seq,seq[1:]))

count = 0
for d in range(1,7):
    for indices in combinations_with_replacement(range(1,d+2),d+1):
        for signs in product((-1,1),repeat=len(set(indices))):
            choice = dict(zip(sorted(set(indices)),signs))
            seq = tuple(i*choice[i] for i in indices)
            faces = [seq[:j]+seq[j+1:] for j in range(d+1)]
            assert sum(alternating(f) and f[0]>0 for f in faces)%2 == alternating(seq)
            count += 1
print("Alternating-face parity on", count, "simplex labellings")
