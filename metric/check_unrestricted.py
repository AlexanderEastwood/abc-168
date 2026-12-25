"""Small unrestricted examples. Coordinates are actual nonzero binary vectors."""
from itertools import combinations_with_replacement
from functools import reduce
from operator import xor


def optima(slots):
    cols = sorted(set(slots))
    outer = {x: sum(x << (i*6) for i in range(6) if x >> i & 1) for x in cols}
    m = reduce(xor, (outer[x] for x in slots))
    totals = [0]
    for x in cols:
        totals += [a ^ outer[x] for a in totals]
    words = [tuple(x for i,x in enumerate(cols) if j >> i & 1)
             for j,a in enumerate(totals) if a == m]
    best = min(map(len, words))
    return (len(words), sorted(w for w in words if len(w) == best))


triples = [w for w in combinations_with_replacement([7,8,10,11,12,13], 3)
           if sum(w) <= 26 and sum(w) % 2 == 0]
assert all(x[-2] < x[-1] for x in triples if sum(x) == 26)
assert [x for x in triples if sum(x) < 26] == [(7,7,8), (7,7,10), (8,8,8)]
print("Weight triples before intersections:", triples)
cases = [
    list(range(4,12)) + list(range(1,4)) + [4,8],
    list(range(4,16)) + [1],
    list(range(4,12)) + list(range(16,20)) + [12],
    list(range(8,16)) + list(range(12,16)) + [1]
]
for slots in cases:
    n, choices = optima(slots)
    print("Feasible count",n,"optimal choices",choices)
    assert len(choices) >= 2
