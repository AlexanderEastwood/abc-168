"""Simultaneous short-time and large-degree checks."""
from fractions import Fraction as F
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def divisors(n):
    for i in range(1, isqrt(n)+1):
        if n % i == 0:
            yield i
            if i*i != n:
                yield n//i


cap = 512
Jset = {x*x+y*y for x in range(cap) for y in range(cap)
        if gcd(x,y) == 1 and x*x+y*y <= cap*cap}
freq2 = set()
for D in range(1, cap+1):
    if D % 2 == 0:
        h = 5*D*D//2
        for J in divisors(h):
            if J not in Jset:
                continue
            for u in divisors(h//J):
                v = h//(J*u)
                if u < v and (u+v) % 4 == (v-u) % 6 == 0:
                    M = (u+v)//4
                    freq2.add(F(2*J*M*M, D*D))
    if D >= 32:
        first, second = sorted(freq2, reverse=True)[:2]
        assert second <= first*(1-F(1, 2*D))**2
        n = D//8
        t = n-1 if n % 3 == 0 else n
        assert first == F(2*(1+10*t*t)**2, (8*t)**2)
        z2 = F(32, (8*t)**2)
        assert (5/(1+F(1, D))-z2)/(5+z2) >= F(1, 2)
        assert (1+F(1, D))**2 < F(10,9)
print("PASS exact runner-up frequency bounds, budgets 32 to 512")

for alpha in (F(1), F(8, 5), F(50), F(100000)):
    T = F(1, 100*alpha.numerator)
    for j in (1, 2):
        k2 = (j+1)**2*alpha**2 - 1
        ell2 = k2/alpha**2
        assert 3 <= ell2 <= 9
        assert (alpha*T)**(2*j)*alpha**(2-2*j)*ell2 == k2*T**(2*j)
assert F(5,4)**4*F(1,5) < 1
print("PASS scaled signal factors and late-mode ratio bound")
