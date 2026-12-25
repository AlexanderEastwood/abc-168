"""Numerical substitutions over the rationals, with an independent construction of M."""
from random import Random
from sympy import Rational as Q, diag
from independent import rows
from ratio import pair
from generic import quotient

original = [10,14,15,28,32,33,9,13,17,0]
base = Q(1,2), Q(1), Q(2)
samples = [(base, k) for k in [(6,10,9), (2,4,1), (1,2,3), (1,0,0), (1,1,0)]]
rng = Random(59168)
while len(samples)<25:
    a,b = [Q(rng.randint(1,9),rng.randint(1,9)) for i in range(2)]
    d = a,b,1/(a*b)
    if len(set(d)) != 3:
        continue
    k = tuple(Q(rng.choice([-1,1])*rng.randint(1,9),rng.randint(1,6)) for i in range(3))
    samples.append((d,k))

def det(A):
    return A.det(method="domain-ge")

for n,(d,k) in enumerate(samples):
    u,v = rows(d,k,1), rows(d,tuple(-x for x in k),1)
    M = diag(u[0],v[0]).col_join(u[1].row_join(-v[1])).col_join(u[2].row_join(-v[2]))
    other,G = pair(d,k)
    assert M==other and (M*G).is_zero_matrix
    J = list(G.T.rref()[1])
    assert len(J)==10
    q = quotient(d,k)
    g = det(G[J,:])
    f = det(M[:,[i for i in range(36) if i not in J]])
    assert g and abs(f)==abs(g*q)
    if n==0:
        assert not q and M.rank()==25
        print("Full support, zero factor, first derivative rank 25.")
    if n==1:
        assert not det(G[original,:]) and q
        print("Original pivot zero, alternate pivot nonzero, rank 26.")
print("All 25 rational comparisons passed, including all row entries and alternate minors.")
