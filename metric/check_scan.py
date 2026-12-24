"""Exact spacing and optimization checks for scan.md."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Use Python without -O.")

weights = [1,3]
for _ in range(101):
    weights.append(6*weights[-1]-weights[-2])
gammas = [1,F(5,2),F(9,2),F(4999,1000)]
count = 0
for a,q,b in zip(weights[1:],weights[2:],weights[3:]):
    assert a+b == 6*q and a*b == q*q+8
    assert 5*a < q < 6*a
    # The true logarithm log(q/a) is strictly between 0 and 2 since
    # exp(2)>1+2+2+4/3>6. Use both rational endpoints.
    r = F(1,a)-F(1,q)
    for gamma in gammas:
        if (5-gamma)*q <= 2+F(8,q):
            continue
        assert gamma*q+F(a*b,q) < 6*q
        lower = (gamma*q-a)/r
        upper = (gamma*q-a+2)/r
        assert a*a < lower < upper < a*b
        for L in (lower,upper):
            # The optimum is interior. The competitor gaps are affine in L.
            assert all(a+L/a < p+L/p for p in weights[1:] if p!=q and p!=a)
        count += 1
print("Bracketed maximizers and verified competitors:",count)
print("Candidate labels 17 through index 101, four coefficient bands")
