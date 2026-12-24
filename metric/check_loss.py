"""Checks of channel overlaps, loss allocation and the unknown-loss pilot."""

from cmath import exp
from fractions import Fraction as F
from functools import lru_cache
from math import comb, fsum

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

# Test a spectral value of H, including phases much larger than the loss.
n_spec = 0
for num in (1, 2, 10, 50, 100, 200, 251, 255, 256):
    eta = num / 256
    q = 1 - eta
    for i in range(-300, 301):
        theta = i / 100
        gap = abs(q * exp(1j * theta) + eta * exp(-1j * q * theta / eta) - 1)
        assert gap <= q * theta**2 / (2 * eta) + 2e-14
        n_spec += 1
print("PASS", n_spec, "erasure isometry overlap bounds")

# Six pure states give the exact second moment of a uniform spin.
n_swap = 0
for i in range(-4, 5):
    for j in range(-4, 5):
        for k in range(-4, 5):
            p = i*i+j*j+k*k
            t = F(1-p, 1+p)
            v = tuple(F(2*a, 1+p) for a in (i, j, k))
            assert t*t + sum(a*a for a in v) == 1
            swap_mean = t*t + sum(a*a for a in v) / 3
            assert (3*swap_mean-1)/2 == t*t
            n_swap += 1
print("PASS", n_swap, "exact spin swap and debiasing identities")


def dyadic(K, q):
    """Return success mass, unconditioned inverse-size cost and total probes."""
    k = K
    remaining, weight, first, cost = 1, 0, 0, 0
    while k:
        probes = 2*(2*k-1)
        prob = q**probes
        first += remaining*prob
        weight += remaining*prob/(k*k)
        remaining *= 1-prob
        cost += probes
        k //= 2
    assert cost < 8*K
    return first, weight, cost


n_fallback = 0
for logK in range(8):
    K = 2**logK
    for i in range(49):
        eta = F(i, 64)
        prob, weight, cost = dyadic(K, 1-eta)
        assert prob >= F(1, 16)
        assert weight + 1 - prob <= 1024*(F(1, K*K) + eta**2)
        n_fallback += 1
print("PASS", n_fallback, "exact dyadic fallback sums and costs")


@lru_cache(maxsize=256)
def binomial(n, p):
    return [comb(n, j)*p**j*(1-p)**(n-j) for j in range(n+1)]


def trial(n, ell, q, depth):
    # The first-usable block has variance bounded by a constant times k^-2.
    # Track a unit multiple of that bound and unit cost on total failure.
    if 2*ell <= n:
        K = 1 << (min(n//(1+ell), (depth+1)//2).bit_length()-1)
        pi, weight, cost = dyadic(K, q)
        R = n//K
        var = weight/pi if pi else 0
        assert 2*K-1 <= depth
    else:
        m = (n+n-ell)//(1+n-ell)
        cost = 2*m
        pi = (1-(1-q)**m)**2
        R = n//m
        var = 1
    assert cost*R <= 8*n
    assert -1e-12 <= pi <= 1+1e-12
    pr = binomial(R, min(1, max(pi, 0)))
    assert abs(fsum(pr)-1) < 1e-12
    return pr[0]+var*fsum(pr[i]/i for i in range(1, R+1))


models = 0
for n in (2, 3, 8, 13, 32, 64, 128, 256):
    for q in (0, 1/n**2, 1/n, .1, .25, .45, .5, .7, .9, 1-1/n, 1-1/n**2, 1):
        probs = binomial(n, 1-q)
        for depth in (1, 2, 3, 11, n):
            d2 = max((1+n*(1-q))/(n*(1+n*q)), 1/(n*depth))
            risks = [trial(n, ell, q, depth) for ell in range(n+1)]
            for b in (.125, 2/7, .5, .875):
                # b=s/(s+2+r). Sum conditional bias and amplified variance
                # over all pilot outcomes, clipping at a constant risk.
                terms = []
                for ell, pr in enumerate(probs):
                    D2 = max((1+ell)/(n*(1+n-ell)), 1/(n*depth))
                    terms.append(pr*min(1, D2**b+risks[ell]*D2**(b-1)))
                assert fsum(terms) <= 256*d2**b
                models += 1
print("PASS", models, "finite pilot risk and depth allocation checks")
