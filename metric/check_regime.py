"""Exact finite checks for the two-scale signed-cube experiment."""
from fractions import Fraction as F
from itertools import product
from math import comb


def geometry():
    for k in range(1, 101):
        u = F(k, 1000)
        # Divide the two tangents by sqrt(2).
        p, q = u/(1-u), u/(1+u)
        assert (p-q)/(1+2*p*q) == 2*u*u/(1+u*u)
        # Angles are small, and the scalar component gives the top moment.
        w = ((1+2*p*p)**(-1)+(1+2*q*q)**(-1))/2
        assert w > (1-w)/2
        assert w == (1+3*u**4)/(1+2*u*u+9*u**4)
        # Transverse z=(1,1,0)/4, v=e3, duration u.
        g = 1+u*u/8
        X, Z, c = -u*u/(4*g), u/g, F(1,4)
        assert X/(2*X*X+Z*Z) == -c
        assert Z/(2*X*X+Z*Z) == 1/u
        assert len({(Z*c-X*h)/(1+2*X*c+Z*h) for h in (c,-c)})==1
    print("100 turning boosts preserving a vertical pair")
    print("100 tangent differences and scalar quaternion moments")


def messages():
    for c in (F(j, 100) for j in range(50, 101)):
        # c=cos^2(a). The singular-value bound is tight for the chosen counts.
        d = 1-c
        for h in range(1, 9):
            bound = (h*d+min(h,4)*(c-d))/4
            if h <= 4:
                # For each axis prioritise h//2 directions with one label each.
                # For odd h the last message guesses between the two remaining
                # chosen directions, one per axis.
                per_axis = h//2 + F(h%2, 2)
                got = 2*per_axis*c/4
            elif h == 6:
                got = F(1, 2)+c/2
            elif h == 8:
                got = 1
            else:
                got = F(h,8)
            assert F(h,8) <= got <= bound <= 1
            assert got == bound or (h in (5,7) and c > F(1,2))
    print("408 message comparisons including the unclaimed cases as bounds")


def partitions(n):
    if n == 0:
        yield ()
        return
    for blocks in partitions(n-1):
        for i in range(len(blocks)):
            yield blocks[:i]+(blocks[i]+(n-1,),)+blocks[i+1:]
        yield blocks+((n-1,),)


def deterministic():
    counts = [0]*9
    # Pair i consists of 2*i and 2*i+1. Pairs 0,1 use X, pairs 2,3 use Y.
    attained = set()
    for blocks in partitions(8):
        h = len(blocks)
        counts[h] += 1
        pairs = [[i for i in range(4) if 2*i in B and 2*i+1 in B]
                 for B in blocks]
        doubled = [a for a in pairs if a]
        d = len(doubled)
        assert d <= min(h, 8-h)
        if h >= 4 and d == 8-h:
            assert all(len(a)==1 for a in doubled)
            nx = sum(a[0] < 2 for a in doubled)
            split = sorted([nx,d-nx])
            if h in (5,7):
                assert split == [d//2,(d+1)//2]
            if split == [d//2,(d+1)//2]:
                attained.add(h)
    assert attained == {4,5,6,7,8}
    assert counts[1:] == [1,127,966,1701,1050,266,28,1]
    print(sum(counts), "deterministic classical message partitions")





def chars():
    count = 0
    for n in range(1, 37):
        # Symmetric-power decomposition from adding one spin.
        mult = {0:1}
        for _ in range(n):
            nxt = {}
            for j, m in mult.items():
                for l in (j+1,j-1):
                    if l >= 0:
                        nxt[l] = nxt.get(l,0)+m
            mult = nxt
        assert sum((j+1)*m for j,m in mult.items()) == 2**n
        for i in range(n+1):
            k = abs(n-2*i)
            assert sum(m for j,m in mult.items() if j >= k) == comb(n,i)
            count += 1
        for t in (F(1,3), F(4,5), F(15,17)):
            # SU(2) trace recurrence. The trace on all spins is (2*t)^n.
            traces = [1,2*t]
            for _ in range(2,n+1):
                traces.append(2*t*traces[-1]-traces[-2])
            assert sum(traces[j]*m for j,m in mult.items()) == (2*t)**n
    print(count, "symmetric-power multiplicity checks through 36 spins")


def quaternion(x,y):
    a,b,c,d = x
    e,f,g,h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g+c*e+d*f-b*h, a*h+d*e+b*g-c*f)


def adjoint(x):
    return (x[0],-x[1],-x[2],-x[3])


def distance2(x):
    return 2*(1-x[0])


def dense():
    for h in range(6,18):
        c, d = F(h*h-1,h*h+1), F(2*h,h*h+1)
        u, r = (c,d,0,0), (c,0,d,0)
        factor = 4*distance2(u)
        assert 0 < factor < 1
        for _ in range(8):
            z = quaternion(quaternion(u,r),quaternion(adjoint(u),adjoint(r)))
            assert sum(x*x for x in z)==1
            assert quaternion(u,z)!=quaternion(z,u)
            assert 0 < distance2(z) <= factor*distance2(r)
            r = z
    print("96 nonzero shrinking commutators for transverse rotations")


def odd_gap():
    # x = cos^2(alpha), y = b_2. If the first singular direction is
    # saturated, the operator-norm bound for the second becomes strict.
    from fractions import Fraction as Fr
    cases = 0
    for i in range(51,100):
        x = Fr(i,100)
        for j in range(1,100):
            y = Fr(j,100)
            gap = x + y*(1-x) - max(x,y)
            assert gap == min(y*(1-x),x*(1-y)) > 0
            cases += 1
    splits = 0
    for h in (5,7):
        for mask in range(16):
            left = sum((mask >> j) & 1 for j in (0,1))
            right = sum((mask >> j) & 1 for j in (2,3))
            if left+right == 8-h:
                assert abs(left-right) == 1
                splits += 1
    print(cases, "strict partial-dimension gaps,", splits, "unbalanced residual splits")


if __name__ == "__main__":
    geometry()
    messages()
    deterministic()
    chars()
    dense()
    odd_gap()
