"""Exact checks of mixed-pointer examples, including unequal multiplicities."""
from fractions import Fraction as F
from itertools import product
from math import ceil

# Binary orientation feasibility for all ranks below small cutoffs.
cases = 0
for d, m in product(range(2, 13), repeat=2):
    for d0, r in product(range(1, d), range(1, m+1)):
        n = (d0, d-d0)
        ranks = [(j, m-j) for j in range(1, m)]
        fits = lambda a: all(x*r <= d*y for x, y in zip(n, a))
        assert any(map(fits, ranks)) == (sum(ceil(F(x*r, d)) for x in n) <= m)
        assert any(min(a) >= r for a in ranks) == (m >= 2*r)
        if r == m:
            feasible = [a for a in ranks if fits(a)]
            assert len(feasible) == int((m*d0) % d == 0)
            assert all(a[0]*d == m*d0 for a in feasible)
        cases += 1
print('Binary dimension cases:', cases)

# Build the endpoint permutation for maximally mixed exact detectors.
# Each exchanged pair uses the signed matrix [[0,-1],[1,0]].
def test(n, u, v):
    data = [i for i, k in enumerate(n) for _ in range(k*u)]
    readout = [i for i, k in enumerate(n) for _ in range(k*v)]
    blocks = {(i, j): [] for i, j in product(range(len(n)), repeat=2)}
    for x, a in product(range(len(data)), range(len(readout))):
        blocks[data[x], readout[a]].append((x, a))
    U = {}
    for (i, j), states in blocks.items():
        assert len(states) == len(blocks[j, i])
        for s, t in zip(states, blocks[j, i]):
            U[s] = (t, 1 if i <= j else -1)
    assert len(set(t for t, _ in U.values())) == len(U) == len(data)*len(readout)
    moved = 0
    for (x, a), ((y, b), sign) in U.items():
        assert readout[b] == data[x]
        assert U[y, b] == ((x, a), sign if data[x] == readout[a] else -sign)
        moved += int((x, a) != (y, b))
    for x in range(len(data)):
        repeat = sum(data[U[x, a][0][0]] == data[x] for a in range(len(readout)))
        assert F(repeat, len(readout)) == F(n[data[x]], sum(n))
    p = [F(k, sum(n)) for k in n]
    cost = F(moved, 4*len(U))
    assert cost == (1-sum(x*x for x in p))/4
    if len(n) == 2:
        assert cost == 2*p[0]*p[1]/4
    return cost

for n in [(1, 1), (3, 5), (1, 2), (1, 2, 4), (1, 1, 1, 3)]:
    costs = {test(n, u, v) for u in range(1, 4) for v in range(1, 4)}
    assert len(costs) == 1
    print('Relative ranks', n, 'minimum TA divided by pi squared', costs.pop())

# Rank-three pointer blank in six dimensions, equal priors.
# In the readout basis each w_j = (a_0j + a_1j)/sqrt(2).
# A plane rotation maps it to cos(delta)*a_ij + sin(delta)*a_(1-i)j.
weights = [F(1, 2), F(1, 3), F(1, 6)]
for good, bad in [(F(1), F(0)), (F(4, 5), F(3, 5)), (F(12, 13), F(5, 13))]:
    assert good*good + bad*bad == 1
    # Output pointer amplitudes for each branch and eigenlabel.
    def out(i, j):
        return [F(0) if k != j else good if i == a else bad
                for a in range(2) for k in range(3)]
    for j, k, i in product(range(3), range(3), range(2)):
        assert sum(x*y for x, y in zip(out(i, j), out(i, k))) == int(j == k)
    # Check each outcome and each data matrix unit after tracing out the pointer.
    for i, h, a in product(range(2), repeat=3):
        val = sum(w*out(i,j)[3*a+k]*out(h,j)[3*a+k]
                  for j, w in enumerate(weights) for k in range(3))
        assert val == (good if i == a else bad)*(good if h == a else bad)
    print('Three eigenlabels, all conditional matrix units, error', bad*bad)
