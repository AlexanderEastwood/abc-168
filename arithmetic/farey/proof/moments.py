"""Arithmetic sweep and an independent neighbor check. Python 3.9+."""
from math import gcd, isqrt
from functools import lru_cache


@lru_cache(None)
def counts(n):
    # Number of primitive pairs by inclusion-exclusion. No primitive
    # vector at these levels is fixed by negation.
    factors = [p for p in range(2, n+1) if n % p == 0 and prime(p)]
    primitive = n**2
    for p in factors:
        primitive = primitive//(p*p)*(p*p-1)
    q = primitive//2
    # Grouping the terms for b with equal gcd(b,n) gives the divisor
    # sum in section 3. Loop over b itself for a separate implementation.
    d = 0
    for b in range(n):
        e = gcd(b, n)
        d += e*(1+(2 % e == 0))
    return q, q*n*d


def prime(n):
    return n > 1 and not any(n % p == 0 for p in range(2, isqrt(n)+1))


def witness(n, u, test):
    # Enumerate all vertices independently of the fourth trace formula.
    def edge(x, y):
        return (x[0]*y[1]-x[1]*y[0]) % n in (1, n-1)

    v = [(a, b) for a in range(n) for b in range(n)
         if gcd(a, b, n) == 1 and (a, b) < (-a % n, -b % n)]
    assert len(v) == counts(n)[0]
    return tuple(sum(edge(f, z) and edge(z, test) for z in v) for f in [(1, 0), (u, 0)])


def main():
    assert witness(24, 17, (1, 12)) == (12, 0)
    assert witness(45, 19, (1, 15)) == (15, 0)
    print("Paired-row counts: level 24 (12, 0), level 45 (15, 0)")
    seen = passed = 0
    for l in range(3, isqrt(1000)+1):
        for m in range(l+1, 1000//l+1):
            if gcd(l, m) != 1 or l % 4 == 2 or m % 4 == 2:
                continue
            n = l*m
            q, t = counts(n)
            ql, x = counts(l)
            qm, y = counts(m)
            assert q == 2*ql*qm
            expected = x*y+q//2*n*n
            valid = (prime(l) or l == 4) and (prime(m) or m == 4)
            assert (t == expected) == valid, (l, m, t, expected)
            if n in (12, 15, 24, 45):
                print(f"{l} x {m} : {q} vertices, predicted {expected}, actual {t}")
            passed += t == expected
            seen += 1
    print(f"Printed conditions, both factors > 2, product <= 1000: {seen} pairs")
    print(f"Fourth moments agree {passed}, disagree {seen-passed}. No criterion exceptions.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please enable assertions.")
    main()
