"""Check exact local projections and their normalized probabilities."""
from itertools import product
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

for size in (2, 3, 8, 16, 24, 32):
    # {0,1,3,4} has no nonconstant three-term progression.
    marked = [(x,x+p,x+2*p) for x in range(8) for p in (0,1,3,4)][:size]
    M = 16
    pairs = ((0,1),(1,2),(0,2))
    maps = [{(row[i],row[j]):k for k,row in enumerate(marked)} for i,j in pairs]
    assert all(len(t) == size and len(set(t.values())) == size for t in maps)
    successes = []
    for row in product(range(M),repeat=3):
        out = tuple(t.get((row[i],row[j])) for t,(i,j) in zip(maps,pairs))
        if None not in out:
            successes.append(out)
    assert sorted(successes) == [(j,j,j) for j in range(size)]
    p = Q(len(successes),M**3)
    assert p*p*size <= 1
    print("Labels",size,"accepted terms",len(successes),"probability",p)
d = 1
for n in range(1,1025):
    while 2**(2*d*d-d) < d*8**n:
        d += 1
    M = 3*2**(d*d+d)
    assert M**6 >= 8**(3*n)
    assert M**2 <= 8**n * 2**(10*d+6)
assert 8**10 == 32768**2
print("Capacity and success exponent inequalities verified for 1 to 1024 records.")
