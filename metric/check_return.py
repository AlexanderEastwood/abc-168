"""Exact checks of weighted wire recovery for three stations."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def omega(v):
    x, y, z = sorted(v, reverse=True)
    return x+y+(max(0, (x+y)*z-x*y)**2 / (4*x*y*z) if z else 0)


def boundary(q):
    x, y, z = (1-t for t in q)
    return y*z, z*x, x*y


def majorant(v):
    i, j, k = sorted(range(3), key=lambda i: -v[i])
    if not v[j]:
        return tuple(Q(h == i) for h in range(3))
    w = list(v)
    w[k] = max(w[k], w[i]*w[j]/(w[i]+w[j]))
    total = sum(1/t for t in w)
    return tuple(1-2/(t*total) for t in w)


def splits():
    for row in product(range(10), repeat=3):
        v = tuple(Q(i, 9) for i in row)
        q = majorant(v)
        assert min(q) >= 0 and sum(q) == 1
        f = boundary(q)
        assert omega(f) == 1
        assert all(t <= s*omega(v) for t, s in zip(v, f))
    print("1000 rectangular rates: exact boundary domination, including zeros.")


def layout():
    cases = 0
    for row in product(range(6), repeat=3):
        arms = tuple(map(Q, row))
        S = sum(arms)
        if S == 0:
            continue
        d = tuple(S-a for a in arms)
        if min(arms):
            H = 1/sum(1/a for a in arms)
            q = tuple(H/a for a in arms)
            r2 = arms[0]*arms[1]*arms[2]/S
            four_R_r = d[0]*d[1]*d[2]/S
            assert (S-H)/S == four_R_r/(four_R_r+r2)
            assert S/H-9 == sum((a-b)**2/(a*b) for a,b in zip(arms,arms[1:]+arms[:1]))
        else:
            H = Q(0)
            q = tuple(Q(i == arms.index(0)) for i in range(3))
        assert 9*H <= S and (9*H == S) == (len(set(arms)) == 1)
        assert omega(boundary(q)) == 1 and dot(d,boundary(q)) == S-H
        for i in range(9):
            for j in range(9-i):
                u = Q(i,8), Q(j,8), Q(8-i-j,8)
                actual = dot(d,boundary(u))
                assert actual == S-sum(a*t*t for a,t in zip(arms,u))
                assert S-H-actual == sum(a*(x-y)**2 for a,x,y in zip(arms,q,u))
                cases += 1
    print("215 layouts, including lines:", cases, "exact deficit identities.")


splits()
layout()
for n in range(1, 129):
    b = 3*n
    assert omega((Q(b,2),)*3) == Q(9*b,8)
    assert omega((Q(4*b,9),)*3) == b
    assert 3*Q(4*b,9) == 4*n
print("Unit sides, k = 1 through 128: input 9k/2, return 4k, exact-capacity overhead 1/8.")
