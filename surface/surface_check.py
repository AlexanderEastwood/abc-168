"""Independent finite checks for the compact-surface model. Python 3.9+, stdlib."""
from collections import Counter
from math import gcd, isqrt, sqrt


def prime_factors(n):
    for p in range(2, isqrt(n) + 1):
        if n % p == 0:
            r = 0
            while n % p == 0:
                r += 1
                n //= p
            yield p, r
    if n > 1:
        yield n, 1


def divisors(n):
    out = [1]
    for p, r in prime_factors(n):
        out = [a * p**j for a in out for j in range(r + 1)]
    return out


def scales(d):
    result = 1
    for p, s in prime_factors(d):
        result *= p**(s-1) * (p-1) // 2
    return result


def cusp_counts(d, m):
    """T sends (x,y) to (x+y,y). Count cycles via additive orders."""
    assert m % d == 0 and m % 2
    count = cusps = 1
    for p, r in prime_factors(m):
        t, s = d, 0
        while t % p == 0:
            s += 1
            t //= p
        ns = scales(p**s)
        count *= p**(r-1)*(p+1)*ns
        local = 0
        for i in range(r+1):
            # i = min(v_p(y),r) in a primitive vector (x,y)
            lines = p**r if i == 0 else 1 if i == r else (p-1)*p**(r-1-i)
            width = p**max(0, r-2*i, s-i)
            assert ns*lines % width == 0
            local += ns*lines // width
        cusps *= local
    return count, cusps


def genus(n, c):
    assert (n - 6*c) % 12 == 0
    return 1 + (n - 6*c)//12


def direct(d, m):
    """Generate the congruence labels directly with S,T, then count T cycles."""
    factors = [(p, p**r) for p, r in prime_factors(m)]
    def record(u, v):
        lines = tuple(v*pow(u, -1, q) % q if u % p else
                      q + u*pow(v, -1, q) % q for p, q in factors)
        return (lines, u*u%d, u*v%d, v*v%d)
    pairs = [(1, 0)]
    ids = {record(1, 0): 0}
    perm = []
    for x, y in pairs:
        for u, v in ((-y, x), (x+y, y)):
            k = record(u, v)
            if k not in ids:
                ids[k] = len(pairs)
                pairs.append((u % m, v % m))
        perm.append(ids[k])
    assert sorted(perm) == list(range(len(pairs)))
    widths, seen = Counter(), set()
    for i in range(len(pairs)):
        if i not in seen:
            j = i
            length = 0
            while j not in seen:
                seen.add(j)
                j = perm[j]
                length += 1
            assert j == i
            widths[length] += 1
    return len(pairs), widths


def energy(g, tau=1):
    h = g-1
    return 2*sqrt((1+tau)*(1+h*h)) - 2*h


def main():
    print("d m labels cusps g g_theta energy energy_theta cusp_widths:counts")
    for d, m in [(5, 25), (9, 27), (7, 49), (5, 35), (5, 45), (13, 13)]:
        n, c = cusp_counts(d, m)
        size, widths = direct(d, m)
        assert size == n and sum(widths.values()) == c
        g, gt = genus(n, c), genus(3*n, 2*c)
        print(d, m, n, c, g, gt, f"{energy(g):.6f}", f"{energy(gt):.6f}",
              dict(sorted(widths.items())))
    # Finite check only. The proof in README.md handles all odd levels.
    total = 0
    low_g, low_t = [], []
    for m in range(3, 1002, 2):
        for d in divisors(m):
            if not 1 < scales(d) < scales(m):
                continue
            total += 1
            n, c = cusp_counts(d, m)
            g, gt = genus(n, c), genus(3*n, 2*c)
            assert g >= 0 and gt >= 4
            if g <= 4:
                low_g.append((d, m, g))
            if gt == 4:
                low_t.append((d, m, gt))
    assert low_g == [(5, 25, 0), (9, 27, 1), (7, 49, 3)]
    assert low_t == [(5, 25, 4)]
    print("Mixed odd descriptions through level 1001:", total)
    print("Full modular genus at most 4:", low_g)
    print("Parity subgroup genus 4:", low_t)
    print("PASS")


if __name__ == "__main__":
    main()
