"""One compatible scalar calibration for many events. All tests use integers."""
from itertools import product
from math import gcd, isqrt


def step(x, period, residue, modulus):
    """Combine coprime congruences."""
    z = (residue-x)*pow(period, -1, modulus) % modulus
    return x+z*period, period*modulus


def choose(old, q, new, j, scale):
    fresh = 1
    for i in range(3, 2*j+2, 2):
        if new%i == 0 and q%i and all(i%k for k in range(2, isqrt(i)+1)):
            fresh *= i
    a, h = step(old, q, 0, 1 << j)
    if fresh > 1:
        a, h = step(a, h, 1, fresh)
    m = a+h*((scale-a+h//2)//h)
    assert 2*abs(m-scale) <= h and (m-old)%q == m%(1 << j) == 0
    assert gcd(m, new) == 1 and m>0
    assert fresh <= 2*j+1 and h == (1 << j)*q*fresh
    return m


def pulse(v):
    x, y = v
    return x*x, x*y, y*y


def move(g, s):
    a, b, c = s
    u, v, w, z = g
    return (a*u*u+2*b*u*v+c*v*v, a*u*w+b*(u*z+v*w)+c*v*z,
            a*w*w+2*b*w*z+c*z*z)


def signature(s):
    a, b, c = s
    return (a*c-b*b >= 0 and min(a,c) >= 0, a*c-b*b == 0)


def scaled(v, k):
    return tuple(k*x for x in v)


def check(all_odd):
    generators = ((1,0,2,1), (0,1,1,2), (0,1,-1,2))
    L, m = 7, 1
    events = set(product(range(-2,3), repeat=3))
    events.update(pulse(v) for v in product(range(-3,4), repeat=2))
    count = 0
    for j in range(1, 6):
        q = L**3
        Lnew = L**4*(2*j+1 if all_odd else 1)
        new = Lnew**3
        z = choose(m, q, new, j, Lnew)
        assert new%q == 0 and new%7 == 0
        if j >= 2:
            H = isqrt((new-1)//2)
            # Test dyadic targets with all denominators available so far.
            for b in range(j+1):
                d = 1 << b
                inv = pow(d,-1,q)
                recover = pow(z,-1,new)
                for T in events:
                    X = scaled(T,z//d)
                    assert max(map(abs,X)) <= H
                    assert all((x-m*inv*t)%q == 0 for x,t in zip(X,T))
                    assert all((d*recover*x-t)%new == 0 for x,t in zip(X,T))
                    assert signature(X) == signature(T)
                    for g in generators:
                        Y = move(g,X)
                        assert max(map(abs,Y)) <= H
                        assert Y == scaled(move(g,T), z//d)
                        assert signature(Y) == signature(T)
                    count += 1
        L, m = Lnew, z
    if all_odd:
        assert all(L**3 % i == 0 for i in range(3,12,2))
    print("all odd" if all_odd else "seven", count, "dyadic samples,", (L**3).bit_length(),
          "bits in final modulus, error bounded by 2^(-%d)" % (L.bit_length()-abs(m-L).bit_length()-1))


if __name__ == "__main__":
    check(False)
    check(True)
