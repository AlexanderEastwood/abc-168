"""Exact examples of optimal pointer masses and permutation covariance."""
from fractions import Fraction as F
from itertools import product


# Three outcomes. Angles here are measured in units of pi.
# s=(cos^2(pi/4), cos^2(pi/3), cos^2(pi/3)).
s = (F(1, 2), F(1, 4), F(1, 4))
theta = (F(1, 4), F(1, 3), F(1, 3))
p_sq = (16, 3, 3)  # squared prior weights, before normalization
delta = F(1, 6)
eps = F(1, 4)
# sin^2(2 theta) = 4 s (1-s). All marginal magnitudes are positive.
marginal_sq = [p * (a-delta)**2 / (z*(1-z))
               for p, a, z in zip(p_sq, theta, s)]
assert len(set(marginal_sq)) == 1 and all(a > delta for a in theta)
assert sum(s) == 1 and max(s) < 1-eps
for i in range(3):
    probs = [1-eps if i == j else eps*s[j]/(1-s[i]) for j in range(3)]
    assert sum(probs) == 1
    if i == 1:
        assert probs == [F(1,6), F(3,4), F(1,12)]
print("Three outcomes, squared marginal in pi units", marginal_sq[0])
print("Wrong answers on branch two", F(1,6), F(1,12))


# Single direction actions on the projective line modulo seven.
def direction(x, y):
    if x % 7:
        return (1, y*pow(x, -1, 7) % 7)
    assert y % 7
    return (0, 1)


moves = [lambda x, y: (x, 2*x+y),
         lambda x, y: (y, x+2*y),
         lambda x, y: (y, 2*y-x)]
dirs = sorted({direction(x, y) for x, y in product(range(7), repeat=2)
               if x or y})
assert len(dirs) == 8
labels = list(product(dirs, repeat=2))
assert len(labels) == 64
# Unnormalized optimal positive amplitudes for error 63/79.
# Multiplying by 1/sqrt(79) gives the calibrated isometry.
def amplitude(i, j):
    return 4 if i == j else 1


for i in labels:
    assert sum(amplitude(i, j)**2 for j in labels) == 79
for name, requests in [('independent', [(0,), (1,)]),
                       ('overlapping', [(0, 1), (1,)])]:
    # The binary incidence matrix has rank two, so its Gram matrix
    # also has rank two here. Both types are needed for the summary.
    assert len(requests) == 2 and requests[0] != requests[1] and all(requests)
    count = 0
    for slots, move in product(requests, moves):
        perm = {}
        for i in labels:
            perm[i] = tuple(direction(*move(*v)) if t in slots else v
                            for t, v in enumerate(i))
        assert set(perm.values()) == set(labels)
        for i, j in product(labels, repeat=2):
            assert amplitude(i, j) == amplitude(perm[i], perm[j])
            count += 1
    print(name, "direction pairs", len(labels), "covariance checks", count)
