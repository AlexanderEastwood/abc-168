"""Exact periodic Radon energy counts. Standard Python, no image matrices."""
from math import gcd
from sys import argv


def powers(n):
    """Yield the exact prime powers p^a via trial division."""
    p = 2
    while p*p <= n:
        a = 0
        while n % p == 0:
            n //= p
            a += 1
        if a:
            yield p, a
        p += 1 if p == 2 else 2
    if n > 1:
        yield n, 1


def phi(p, j):
    return 1 if j == 0 else (p-1)*p**(j-1)


def local(p, a, h):
    """Return z, c, b and the signed trace, in the order of CR.ProductIdentity."""
    g = gcd(p**a, h)
    r = 0
    while g > 1:
        g //= p
        r += 1

    def count(k, j):
        return (p+1)*p**(k-1)*phi(p, j)

    def signed(k, j):
        return count(k, j) if 2 % p**j == 0 else 0

    def layer(f):
        return c + sum(f(k, k-r)-f(k, k-r-1) for k in range(r+1, a+1))

    z = count(a, 0)
    c = count(min(a, r+1), 0)
    return z, c, layer(count), layer(signed)


def minimum(n, h):
    """Distinct functions, minimum real feature count, including the zero lag."""
    if n < 1:
        raise ValueError("side must be positive")
    h %= n
    if not h:
        return 1, 0
    z = c = b = s = 1
    for p, a in powers(n):
        v, w, x, y = local(p, a, h)
        z, c, b, s = z*v, c*w, b*x, s*y
    m = n // gcd(n, h)
    u = 1
    for p, j in powers(m):
        u *= phi(p, j)
    f = z * (1 if m == 2 else u//2)
    assert (b+s) % 2 == 0
    rank = z-c+(b+s)//2
    assert 1 <= rank <= f
    return f, rank


def audit():
    from pathlib import Path
    from runpy import run_path
    prediction = run_path(str(Path(__file__).with_name('composite.py')))['prediction']
    checks = 0
    for n in range(1, 513):
        assert minimum(n, n) == (1, 0)
        reference = {}
        for h in range(1, n):
            g = gcd(n, h)
            if g not in reference:
                reference[g] = prediction(n, g)
            assert minimum(n, h) == reference[g], (n, h)
            checks += 1
    print(f"Matched the divisor formula for {checks} nonzero lags through side 512.")
    for n, h in [(12, 1), (15, 1), (24, 1), (24, 3), (24, 12), (40, 2), (60, 1),
                 (64, 1), (343, 1), (360, 6), (625, 1), (1024, 1), (1920, 1)]:
        print(n, h, *minimum(n, h))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please enable Python assertions.")
    if len(argv) == 3:
        f, r = minimum(int(argv[1]), int(argv[2]))
        print(f"distinct = {f}, minimum = {r}, savings = {f-r}")
    elif len(argv) == 1:
        audit()
    else:
        raise SystemExit("Usage: python3 minimum.py [SIDE LAG]")
