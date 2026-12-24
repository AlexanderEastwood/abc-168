"""Integer tests of a construction in doubled units to allow half-sized blocks."""
from itertools import product
from random import Random

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def plan(b, f, loss, u, total, budgets):
    h = b-f
    cap = min(total, sum(budgets))
    d = [max(0,h-loss-z) for z in u]
    if (sum(u)-max(u) < h or sum(u) < 2*h-loss or
            cap < max(h-f-2*loss,sum(d)) or
            any(z>t for z,t in zip(d,budgets))):
        return 0
    x = min(loss,h//2)
    t = [0,0,0]  # star blocks with a message
    r = [0,0,0]  # silent star blocks
    if min(u) >= x:
        H = h-2*x
        s = min(cap,H)
        t = [max(0,h-x-z) for z in u]
        for i in range(3):
            t[i] += min(s-sum(t),budgets[i]-t[i])
        assert sum(t) == s
        y = H-s
        case = 1
    else:
        i = u.index(min(u))
        x = u[i]
        t[i] = d[i]
        r[i] = h-2*x-t[i]
        y = 0
        case = 2

    dims = [x+y+sum(t)+sum(r)-t[i]-r[i] for i in range(3)]
    assert min(t+r+[y,f-y,x]) >= 0
    assert 2*x+2*y+f-y+sum(t)+sum(r) == b
    assert all(a <= z for a,z in zip(dims,u))
    assert all(a <= z for a,z in zip(t,budgets))
    assert sum(t) <= total and x+sum(r) <= loss
    assert not (loss == f == 0) or all(z%2 == 0 for z in t)
    return case


def deterministic():
    count = 0
    for b in range(1,5):
        stars = [(i,j,b-i-j) for i in range(b+1) for j in range(b-i+1)]
        for indexed in product(range(b+1),repeat=6):
            u, limits = indexed[:3], indexed[3:]
            feasible = any(all(t[i] <= limits[i] and b-t[i] <= u[i]
                               for i in range(3)) for t in stars)
            actual = plan(2*b,0,0,[2*i for i in u],2*b,[2*i for i in limits])
            assert bool(actual) == feasible
            count += 1
    print("Sender-limited deterministic allocations:",count,"integer budgets.")


def rates():
    rng = Random(3508)
    counts = [0,0,0]
    for _ in range(20000):
        b = 2*rng.randint(1,40)
        draw = lambda: 2*rng.randint(0,b//2)
        counts[plan(b,draw(),draw(),[draw() for _ in range(3)],draw(),
                    [draw() for _ in range(3)])] += 1
    assert min(counts)>0
    print("Rate budgets, excluded / all pairs fit / one pair small:", *counts)


deterministic()
rates()
