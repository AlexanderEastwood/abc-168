"""Primitive pulse audit. All congruence and height certificates use integers."""
from decimal import Decimal as D, localcontext
from itertools import product
from math import gcd, isqrt


def small(p, n, expected):
    q = p**n

    def center(x):
        return (x+q//2)%q-q//2

    points = {tuple(map(center, (a*a, a*b, b*b)))
              for a, b in product(range(q), repeat=2) if a%p or b%p}
    points = {(a, b, c) for a, b, c in points if gcd(a, b, c) == 1}
    assert all((c, -b, a) in points for a, b, c in points)
    heights = [(max(abs(a), abs(b), abs(c)), a, b, c) for a, b, c in points]
    first_bad = min((t for t in heights if t[1]*t[3] < t[2]*t[2]
                    or min(t[1], t[3]) < 0), default=None)
    first_loop = min((t for t in heights if t[1]+t[3] <= 0), default=None)
    assert (first_bad, first_loop) == expected
    print("P", q, "first outside PSD", first_bad, "first loop", first_loop)


def witness(p, n):
    q = p**n
    m, b = divmod(n-1, 4)
    b += 1
    h = m//2
    # Decimal arithmetic proposes a candidate. Integers certify it.
    with localcontext() as ctx:
        ctx.prec = 100
        R = D(p**b).sqrt()
        t = D(1)/D(2).sqrt()
        d = t + D(10*p*p+100)/D(p**h)
        assert d < 1
        beta = (R*R-R*d).sqrt()
        alpha = (beta-R*t)/(R*d)

        def near(v):
            k = int(v.to_integral_value())
            return k if k%p else k+(1 if v >= k else -1)

        r, s = near(alpha*p**h), near(beta*p**(m-h))
    g, j = p**m+r*s, r*p**(m-h)
    k, l = s*p**h, p**m
    assert g*l-j*k == p**(2*m) and g%p and not j%p
    A, B, C = g*g-p**b*j*j, g*k-p**b*j*l, k*k-p**b*l*l
    assert A*C-B*B == -q and gcd(A, B, C) == 1
    root = g%p
    for i in range(1, n):
        root += p**i*((A-root*root)//p**i * pow(2*root,-1,p)%p)
    y = B*pow(root,-1,q)%q
    assert (root*root%q, root*y%q, y*y%q) == (A%q, B%q, C%q)
    H = max(abs(A), abs(B), abs(C))
    assert 2*H*H > q and 2*H < q and A+C < 0
    # Heights computed after the first pulse, the two diagonal runs and the rotation.
    u = -A-C
    assert max(map(abs,(A+u, C+u))) <= H and A+u+C == C+u+A == 0
    assert H <= isqrt(q//2)+1+(20*p*p+200)*(1+isqrt(q))//p**h
    print("p", p, "n", n, "negative trace pulse verified, H/sqrt(P)", round(float(D(H)/D(q).sqrt()),8))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    small(7, 2, ((6,-6,-5,4), (6,-6,-5,4)))
    small(7, 3, ((17,-6,-17,9), (19,-19,-18,1)))
    for p in (3, 7, 11):
        for n in range(113,117):
            witness(p, n)
