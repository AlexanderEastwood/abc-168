"""Rational checks for curvemenu.md. Run without -O."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb

if not __debug__:
    raise RuntimeError("Checks require assertions.")

# Exact rational solutions at s=1, with common known A=z and I.
# Test the implicit Jacobian by differentiating the polynomial equations.
records = 0
for i in range(112,123):
    c = F(i,100)
    z = F(3,2)-c*c
    A = z
    I = 1/(2*c*c)
    m = c*(1-z)/z
    dmdz = -(1-z)/(2*c*z)-c/(z*z)
    assert dmdz < 0
    for a,b in combinations([3,17,99,577,3363],2):
        if not a < m < b:
            continue
        p = (b-m)/(b-a)
        assert 0 < p < 1
        mean = p*a+(1-p)*b
        second = p*a*a+(1-p)*b*b
        variance = second-mean**2
        assert z*mean == c*(1-z)
        assert variance == (m-a)*(b-m) > 0
        # Increase p, decrease the other coefficient.
        ds = (a-b)/(dmdz*z*mean-variance)
        dz = A*mean*ds
        dc = -dz/(2*c)
        dI = dz/(2*c**4)
        assert A*((a-b)+second*ds) == dc*(1-z)-c*dz
        assert 2*c*dc+dz == 0
        assert 2*c*c*dI+4*c*I*dc == 0 and dI > 0
        records += 1
print("Rational profile, Jacobian and orientation checks:",records)

# A single prefix with many candidates. They agree on the trace at
# s=1 but the variance and hence the derivatives in log A differ.
c = F(6,5)
z = F(3,2)-c*c
m = c*(1-z)/z
variances = [(m-a)*(b-m) for a,b in product([3,17],[99,577,3363,19601])]
assert min(variances) > 0 and len(set(variances)) == len(variances)
print("Common-prefix profiles on distinct supports with different slopes:",len(variances))

# Test the leading exponents of Taylor monomials in the explicit menu.
# For each multi-index of degree <= d, the tail has leading power
# 2^(-sum a_j B_next^j). In large enough base these exponents are
# distinct. The proof in the text handles arbitrarily large d.
def low_degree(n,d):
    if n == 0:
        yield ()
        return
    for j in range(d+1):
        for r in low_degree(n-1,d-j):
            yield (j,)+r

cases = 0
for N in range(1,8):
    B = 2
    while B <= 20:
        B = B**(N+1)
    nxt = B**(N+1)
    for degree in (1,2,5,10):
        assert nxt > degree*B**N
        exponents = [sum(a*nxt**j for j,a in enumerate(t,1))
                     for t in low_degree(N,degree)]
        assert len(set(exponents)) == len(exponents) == comb(N+degree,N)
        cases += len(exponents)
print("Distinct exponents within each menu and degree, total:",cases)
