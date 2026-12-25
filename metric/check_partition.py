"""Exact checks for the detector energy partition and the two optimal updates."""
from fractions import Fraction as F
from itertools import product

count = 0
for n in range(3, 18):
    for a,b,c in product(range(n+1), repeat=3):
        W = a+b+c
        if W >= n:
            continue
        weights = (a,b,c)
        labels = {sum(w*t for w,t in zip(weights,s)) for s in product((0,1),repeat=3)}
        m = min(abs(W-2*t) for t in labels)
        balanced = {t for t in labels if abs(W-2*t) == m}
        for e in range((n+1)//2):
            scores = {}
            for t in labels:
                if max(t,W-t) > e:
                    continue
                # x and y are the two error budgets with denominator n-W.
                x,y = e-W+t, e-t
                assert 0 <= x and 0 <= y and x+y == 2*e-W < n-W
                assert (n-W-x)*(n-W-y) - x*y == (n-W)*(n-2*e)
                # sin(D') = sqrt(constant + eta0*eta1) - sqrt(eta0*eta1).
                # Hence smaller D' is equivalent to larger x*y.
                scores[t] = x*y
            assert bool(scores) == (2*e >= W+m)
            if scores:
                assert {t for t in scores if scores[t] == max(scores.values())} == balanced
            count += 1
print('Integer detector partitions and tolerances checked',count)

eps,C = F(1,4), F(3,4)
updates = []
for s in [(eps,0), (0,eps)]:
    x,y = (eps-s[1])/C, (eps-s[0])/C
    assert s[0]+C*(1-x) == 1-eps and s[0]+C*y == eps
    assert s[1]+C*(1-y) == 1-eps and s[1]+C*x == eps
    assert s[0]*y == 0
    updates.append(s[0]**2 + C**2*(1-x)*y)
assert updates == [F(1,16), F(3,16)]
print('Squared outcome-zero coherence multipliers', *updates)
