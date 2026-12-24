#!/usr/bin/env python3
"""Exact checks for the scalar-momentum and parabolic-kick propositions.
Python 3.9 or newer. Only the standard library is needed.
"""
from collections import Counter
from fractions import Fraction
from itertools import product


def times(a, b, m):
    x, y, z, w = a
    r, s, t, u = b
    return tuple(i % m for i in (x*r+y*t, x*s+y*u, z*r+w*t, z*s+w*u))


def inv(g, m):
    a, b, c, d = g
    assert (a*d-b*c) % m == 1
    return d, -b % m, -c % m, a


def comm(g, h, m):
    return times(times(g, h, m), times(inv(g, m), inv(h, m), m), m)


def check_commutators(p):
    for j in range(1, 5):
        n, t = p**(j+2), p**j
        up = lambda q: (1, q, 0, 1)
        low = lambda q: (1, 0, q, 1)
        diag = (1+p, 0, 0, pow(1+p, -1, n))
        assert comm(up(p), low(t), n) == ((1+p*t) % n, 0, 0, (1-p*t) % n)
        assert comm(diag, up(t), n) == up(2*p*t)
        assert comm(diag, low(t), n) == low(-2*p*t % n)


def generators(p):
    # Nonzero rank-one nilpotents and zero, sampled by signed vectors.
    counts = Counter()
    for r, s in product(range(p), repeat=2):
        for a in range(1, p):
            counts[-a*r*s % p, a*r*r % p, -a*s*s % p] += 1
    assert len(counts) == p*p and set(counts.values()) == {p-1}
    assert all((b*b+c*d) % p == 0 for b, c, d in counts)
    return list(counts)


def check_momenta(p, nulls):
    # The point in the base fiber is x=(u,v), the covector k=(i,j).
    # A traceless matrix is stored as its top-left, top-right and bottom-left.
    half = pow(2, -1, p)
    lines = [(-s % p, 1, -s*s % p) for s in range(p)] + [(0, 0, 1)]
    count = Counter()
    for u, v in product(range(p), repeat=2):
        if (u, v) <= (-u % p, -v % p):
            continue  # exclude 0 and take one representative of each sign pair
        for i, j in product(range(p), repeat=2):
            alpha = (u*i+v*j) * half % p
            b, c, d = (u*i-alpha) % p, u*j % p, v*i % p
            q = (b*b+c*d) % p
            assert q == alpha*alpha % p
            category = 'fixed' if (i, j) == (0, 0) else ('null' if q == 0 else 'split')
            eig_lines = sum((2*b*h+c*f+d*e) % p == 0 for h, e, f in lines)
            assert eig_lines == dict(fixed=p+1, null=1, split=2)[category]
            # Exact Fourier multiplier from phase multiplicities.
            phases = Counter((i*(h*u+e*v)+j*(f*u-h*v)) % p for h, e, f in nulls)
            assert len({phases[r] for r in range(1, p)}) == 1
            eigenvalue = Fraction(phases[0]-phases[1], p*p)
            assert eigenvalue == Fraction(eig_lines-1, p)
            count[category] += 1
    base = (p*p-1)//2
    assert count == {'fixed': base, 'null': base*(p-1), 'split': base*p*(p-1)}
    return count


def check_reset(p, nulls):
    # Action on the lifts of e1. The first digit is scale, the second direction.
    full = Counter((h, f) for h, e, f in nulls)
    assert len(full) == 1+p*(p-1)
    assert full[0, 0] == p and full[1, 0] == 0
    mixed = Counter(f for h, e, f in nulls)
    assert mixed == Counter({i: p for i in range(p)})
    # Controls. Exclude zero (uniform over nonzero parabolic generators).
    nz = Counter(f for h, e, f in nulls if (h, e, f) != (0, 0, 0))
    assert nz[0] == p-1 and all(nz[i] == p for i in range(1, p))
    # Uniform over all traceless generators also resets the full pair.
    general = Counter((h, f) for h, e, f in product(range(p), repeat=3))
    assert len(general) == p*p and set(general.values()) == {p}
    # Original pulse at depth 3, enumerated at the precision it uses.
    n, slopes = p*p, Counter()
    units = [a for a in range(n) if a % p]
    for r, s in product(range(n), repeat=2):
        for a in units:
            y = -a*s*s * pow(1-p*a*r*s, -1, n) % n
            slopes[y] += 1  # slope divided by p, modulo p^2
    assert set(slopes) == {0, *units}
    assert Fraction(slopes[0], sum(slopes.values())) == Fraction(1, p)
    # Alternative lift law. A uniform traceless second digit restores all
    # next-direction values without changing the first-order marginal.
    lifted = Counter((f+p*(z-f*h)) % n for h, e, f in nulls for z in range(p))
    assert len(lifted) == n and set(lifted.values()) == {p}
    return len(slopes)


if __name__ == '__main__':
    print(' p   fixed   null   split   fixed+null   full   reachable slope lifts mod p^3')
    for p in (3, 5, 7, 11):
        check_commutators(p)
        cone = generators(p)
        c = check_momenta(p, cone)
        n = check_reset(p, cone)
        print(f"{p:2} {c['fixed']:7} {c['null']:6} {c['split']:7} "
              f"{c['fixed']+c['null']:12} {sum(c.values()):6} {n:10} / {p*p}")
    print('PASS. Exact commutators through depth six, Fourier eigenvalues,')
    print('      one-step reset, omitted-zero and alternative-lift controls.')
