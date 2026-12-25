"""Exact energy blocks, label readout and rotations in the exchange example."""
from collections import Counter
from fractions import Fraction as F
from itertools import product


for m in range(2, 13):
    labels = range(m)
    blank = (1, 0)
    pointer = [blank] + list(product([0, 2], range(1, m)))
    assert Counter(e for e, j in pointer) == {0:m-1, 1:1, 2:m-1}
    r = Counter([1])
    q = [Counter(e for e, j in pointer if i == j) for i in labels]
    for i, t in product(labels, range(4)):
        assert sum(r[t-g] for g in range(2)) <= sum(q[i][t-g] for g in range(2))
    assert sum(r[1] for i in labels) > sum(q[i][1] for i in labels)
    basis = set(product(labels, [0, 1], pointer))
    planes = {}
    for i, g in product(range(1, m), [0, 1]):
        x = (i, g, blank)
        y = (i, 1-g, (2*g, i))
        assert x in basis and y in basis and x not in planes and y not in planes
        planes[x] = y, 1
        planes[y] = x, -1
    assert len(planes) == 4*(m-1)
    for a,b,h in [(0,1,1), (3,4,5), (5,12,13)]:
        c, s = F(a,h), F(b,h)
        assert c*c+s*s == 1
        images = {}
        for x in basis:
            if x in planes:
                y, sign = planes[x]
                images[x] = {x:c, y:s*sign}
            else:
                images[x] = {x:F(1)}
            for y in images[x]:
                assert x[0] == y[0] and x[1]+x[2][0] == y[1]+y[2][0]
        for x,y in product(basis, repeat=2):
            if images[x].keys().isdisjoint(images[y]):
                assert x != y
                continue
            ip = sum(v*images[y].get(z,0) for z,v in images[x].items())
            assert ip == (x == y)
        for i, g, k in product(labels, [0,1], [0,1]):
            u = images[i,g,blank]
            v = images[i,k,blank]
            ok = sum(w*v.get(z,0) for z,w in u.items() if z[2][1] == i)
            assert ok == (g == k)*(1 if i == 0 else s*s)
print("2 through 12 labels, convolution capacities and energy blocks verified")
print("Exact rotations, unitarity and branch effects at errors 0, 9/25, 25/169")

# A zero-energy register distinguishes two optimal, repeatable binary readouts.
basis = set(product(range(2), range(2), range(3), range(2)))
for change in (0, 1):
    pairs = {}
    for g,z in product(range(2),repeat=2):
        x,y=(1,g,1,z),(1,1-g,2*g,z^change)
        pairs[x],pairs[y]=y,x
    U={x:pairs.get(x,x) for x in basis}  # Ignore signs in the return direction.
    assert set(U.values())==basis and len(pairs)==8
    for x,y in U.items():
        assert x[0]==y[0] and x[1]+x[2]==y[1]+y[2]
        if x[2]==1:
            assert int(y[2]!=1)==x[0]
            assert y[3]==x[3]^(x[0]*change)
    print("Four right-angle rotations, branch-one register from zero to",change)
