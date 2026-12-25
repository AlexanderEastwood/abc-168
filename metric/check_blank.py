"""Arithmetic for a blank workspace and test-dependent programs."""
from fractions import Fraction as F
from itertools import product
from math import ceil


def shear(p):
    # Points modulo 49, with an unordered sign pair above each line.
    x, y = p
    if x == 1:
        return (1, (y + 9) % 49)
    assert y == 1 and x % 7 == 0
    # x/(1+9x)=x modulo 49 in this chart. The pair is unchanged modulo 7.
    assert x * pow(1+9*x, -1, 49) % 49 == x
    assert (1+9*x) % 7 == 1
    return (x, 1)


lines = [(1, i) for i in range(49)] + [(i*7, 1) for i in range(7)]
counts = {1:0, 49:0}
for p in lines:
    q = shear(p)
    k = 1
    while q != p and k < 49:
        q = shear(q)
        k += 1
    assert q == p
    # Each line has 6/2=3 nonzero pair labels. On the moving chart
    # the first component is unchanged and can index all three.
    counts[k] += 3
assert counts == {1:21, 49:147}
print('Single hidden record: 21 fixed labels and three 49-cycles.')


def record_counts(hidden):
    fixed = F(1, 8)**hidden
    background = (1-fixed)/49
    return (3584*(fixed+background), 3584*background)


source = record_counts(1)
target = record_counts(3)
assert source == (512,64) and target == (80,73)
assert (21**4*168**10) % 3584 == 0
assert F(1,512)+F(511,512*49) == F(80,3584)
ratio = max(x/y for x,y in zip(source,target))
assert ratio == F(32,5) and ceil(ratio)==7
# pi > 3.14 implies the angular lower bound exceeds 0.04 in chordal norm.
theta = (F(314,100)/49 - F(24,1000))/2
assert 2*(theta-theta**3/6)>F(4,100)
for r in range(1, 101):
    d = ceil(ratio*r)
    assert d>=r and (d-1)*80<512*r<=d*80 and 64*r<=73*d
assert ratio*5==32
print('Exact workspace ratio 32/5. First 100 input dimensions checked.')
print('Dimensions 1 to 6 have error above 0.04. Dimension 7 fits all record multiplicities.')


def spin_counts(n):
    labels = {}
    for signs in product((-1,1),repeat=2*n):
        key = sum(signs[:n])//2, sum(signs[n:])//2
        labels[key] = labels.get(key,0)+F(1,4**n)
    assert sum(labels.values()) == 1
    return labels


two,four = spin_counts(2),spin_counts(4)
cost = max(two[t]/four[t] for t in two)
assert cost == F(16,9)
assert ratio*cost == F(512,45) and ceil(ratio*cost)==12
# The stated finite upper bound works for both moving cycles and fixed sectors.
assert all(two[t]<=12*four[t] for t in two)
assert all(x*two[t] <= 12*y*four[t] for x,y in zip(source,target) for t in two)
print('Dimension 12 fits all record and spin labels without a limiting target.')

# Quantitative programming example. pi > 3.1415 and the alternating sine bound.
x = F(31415,70000)
b = 2*(x-x**3/6+x**5/120-x**7/5040)
assert b>F(65,100)
assert 4*F(1,100)/(b-F(65,100)) < F(184,1000)
print('At errors 0.65 and 0.01 every program has a partner of overlap below 0.184.')
