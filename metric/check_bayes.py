"""Exact average-error allocation and squared overlap for the binary detector."""
from fractions import Fraction as F


def overlap_test(q, x, y):
    # x,y are the actual conditional errors. The overlap is sin(delta_0+delta_1).
    p = 1-q
    assert 0 <= x and 0 <= y and x+y < 1
    eta = q*x+p*y
    assert eta < min(p,q)
    bound_sq = eta*(1-eta)/(p*q)
    overlap_rational = x*(1-y)+y*(1-x)
    overlap_radical_sq = 4*x*y*(1-x)*(1-y)
    # Compare overlap_rational + sqrt(overlap_radical_sq) with bound_sq.
    slack = bound_sq-overlap_rational
    assert slack >= 0 and slack**2 >= overlap_radical_sq
    assert (p*q*slack)**2-(p*q)**2*overlap_radical_sq == (q*q*x*(1-x)-p*p*y*(1-y))**2
    return slack**2 == overlap_radical_sq


def allocation(q, eta):
    p = 1-q
    x = eta*(p-eta)/(q*(1-2*eta))
    y = eta*(q-eta)/(p*(1-2*eta))
    assert q*x+p*y == eta
    assert overlap_test(q, x, y)
    assert (x == y) == (q == p or eta == 0)
    return x, y


q = F(2,3)
eta = F(1,6)
x, y = allocation(q, eta)
assert (x,y) == (F(1,16),F(3,8))
optimum = eta*(1-eta)/(q*(1-q))
equal_error = 4*eta*(1-eta)
assert optimum == F(5,8) > equal_error == F(5,9)
print("Priors", q, 1-q, "mean budget", eta, "branch errors", x, y)
print("Squared pointer overlap, optimal", optimum, "equal errors", equal_error)

cases = 0
for k in range(1,10):
    q = F(k,10)
    for i in range(16):
        for j in range(16-i):
            x,y = F(i,16),F(j,16)
            eta = q*x+(1-q)*y
            if eta >= min(q,1-q):
                continue
            assert overlap_test(q,x,y) == ((x,y) == allocation(q,eta))
            cases += 1
print("Exact allocation and equality checks", cases)
