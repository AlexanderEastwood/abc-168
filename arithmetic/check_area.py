"""Exact checks for two-column pulses. Standard library only."""
from math import gcd
from itertools import product

I = (1, 0, 0, 1)
J = (0, 1, -1, 0)
ABC = ((1, 0, 2, 1), (0, 1, 1, 2), (0, 1, -1, 2))


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def transpose(x):
    a, b, c, d = x
    return a, c, b, d


def det(x):
    a, b, c, d = x
    return a*d-b*c


def pulse(u):
    return mul(u, transpose(u)), det(u)


def signs(p, depth):
    a, b = next((x, y) for x in range(1, p) for y in range(p)
                if (1+x*x+y*y) % p == 0)
    q = p
    for n in range(1, depth+1):
        v = a, -b, b, a
        s, z = pulse(v)
        assert (1+z) % q == 0 and all((s[i]+I[i]) % q == 0 for i in range(4))
        if p == 7 and n <= 3:
            print(f"q={q}: (a,b)=({a},{b}) gives (-I,-1)")
        a += q*((-(1+a*a+b*b)//q)*pow(2*a, -1, p) % p)
        q *= p


def main():
    assert pulse(I) == pulse(J) == (I, 1)
    n = 0
    for u in product(range(-4, 5), repeat=4):
        s, z = pulse(u)
        assert det(s) == z*z and s[0]+s[3] >= 0
        assert det(tuple(x+z*y for x, y in zip(s, J))) == 2*z*z
        for g in ABC:
            assert pulse(mul(g, u)) == (mul(mul(g, s), transpose(g)), det(g)*z)
        n += 1
    print(f"{n} integer pairs checked for pulse identities and all branches")
    for q in (3, 5, 7, 9):
        count = 0
        for u in product(range(q), repeat=4):
            if gcd(det(u), q) != 1:
                continue
            a, b, c, d = u
            inv = tuple(x * pow(det(u), -1, q) % q for x in (d, -b, -c, a))
            r = mul(mul(u, (1, 0, 0, -1)), inv)
            assert (det(r)+1) % q == 0
            assert all((x-y) % q == 0 for x,y in zip(mul(r, u), (a, -b, c, -d)))
            count += 1
        print(f"q={q}: {count} basis reflections verified")
    primes = [p for p in range(3, 100, 2) if all(p % i for i in range(2, p))]
    for p in primes:
        signs(p, 64)
    print(f"height-one loops verified at {len(primes)} odd primes, depths 1..64")


if __name__ == "__main__":
    main()
