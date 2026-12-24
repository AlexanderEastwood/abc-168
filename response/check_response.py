"""Reproduce the directional contrast calculation. Run without -O.

The general proof is in README.md. Kernel covariance uses exact integer weights.
Floating-point values are used only in the spectral and optimization checks.
"""
from collections import defaultdict
from itertools import combinations, permutations
from math import cos, isclose, pi
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "probes"))
from probe import table

def separation(values):
    ordered = sorted(values)
    return min((b-a for a,b in zip(ordered, ordered[1:])), default=0.0)

def multipliers(p, s, r, law, order):
    """Real response at frequency of order p**order for each hidden scale."""
    n = p ** (r-1)
    assert 0 < order < r and len(law) == n
    assert isclose(sum(law), 1) and min(law) >= 0
    size = p ** order
    scales = {i*i % (p**s) for i in range(p**s) if i % p}
    return [sum(w*cos(2*pi*((z*pow(a,-1,size)) % size)/size)
                for z,w in enumerate(law) if w)
            for a in sorted(scales)]

def check_crowding():
    """Certify a reversal by (h-1)D using only integer rational intervals."""
    from fractions import Fraction as Q

    def bracket(degree, coefficients, starts):
        def poly(x):
            a = 0
            for b in coefficients:
                a = x*a+b
            return a
        # Roots in decreasing order are cos(2 pi j / (2 degree+1)).
        assert len(starts) == degree == len(coefficients)-1
        bounds = [(Q(k, 1000), Q(k+1, 1000)) for k in starts]
        assert all(poly(lo)*poly(hi) < 0 for lo, hi in bounds)
        assert all(u[0] > v[1] for u, v in zip(bounds, bounds[1:]))
        return bounds

    a, b, _ = bracket(3, (8, 4, -4, -1), (623, -223, -901))
    upper7 = 2*Q(7, 12)/(a[0]-b[1])
    assert upper7 < Q(7, 5)
    cos11 = bracket(5, (32, 16, -32, -12, 6, 1),
                    (841, 415, -143, -655, -960))

    def idx(z):
        return min(z % 11, -z % 11)-1

    scales = {k*k % 11 for k in range(1, 11)}
    assert len(scales) == 5
    for freq in range(1, 11):
        rates = []
        for scale in scales:
            j = freq*pow(scale, -1, 11)
            rates.append(tuple((11*x+y)/12 for x, y in
                               zip(cos11[idx(j)], cos11[idx(3*j)])))
        rates.sort(reverse=True)
        assert all(u[0]-v[1] > Q(39, 100)
                   for u, v in zip(rates, rates[1:]))
    print("Exact (h-1)D comparison: p=7 optimum < 1.40, p=11 witness > 1.56")


def check_kernel():
    """Build the two endpoint transition matrices on the actual 168 records.
    Show each has row sum one, is symmetric, and commutes with A, B and C.
    """
    states, cols, moves = table(7,49)
    assert len(states)==168
    indexes = {key:i for i,key in enumerate(states)}
    by_dir=defaultdict(list)
    for i,(tr,d) in enumerate(states):
        by_dir[d].append(i)
    assert len(by_dir)==56 and all(len(v)==3 for v in by_dir.values())

    def line(u,v):
        if u%7:
            return (v*pow(u,-1,49)%49,)
        return (49+u*pow(v,-1,49)%49,)

    for c in (1,2,3):
        rows=[]
        for (tr,d),(u,v) in zip(states,cols):
            # y is any complement of x with det(x,y) = 1
            a,b = (0,pow(u,-1,49)) if u%7 else (-pow(v,-1,49),0)
            pair={indexes[(tr,line(u+i*7*a,v+i*7*b))] for i in (-c,c)}
            assert len(pair)==2
            rows.append(pair)
        for i,pair in enumerate(rows):
            assert all(i in rows[j] for j in pair)
            for g in range(3):
                assert {moves[j][g] for j in pair}==rows[moves[i][g]]
        for d,ix in by_dir.items():
            assert len({states[j][1] for i in ix for j in rows[i]})==6
        # Check the predicted hop lengths on the chart with initial slope 0.
        for i in by_dir[(0,)]:
            scale=cols[i][0]**2%7
            assert {states[j][1][0] for j in rows[i]}=={
                (u*7*pow(scale,-1,7))%49 for u in (c,-c)}
    print("Exact checks passed on 168 records, 56 directions, three symmetric kernels.")

def independent_maximum():
    # For a candidate ordering of all three multipliers, the objective is
    # the minimum of two linear forms in a triangle. Check all corners and
    # intersections of their equality line with the edges in all six orders.
    vertices=[multipliers(7,1,2,[float(z==c) for z in range(7)],1)
              for c in (1,2,3)]
    best=0
    for i,j,k in permutations(range(3)):
        gaps=[(x[i]-x[j],x[j]-x[k]) for x in vertices]
        for (a,b),(c,d) in combinations(gaps,2):
            best=max(best,min(a,b),min(c,d))
            denom=(a-b)-(c-d)
            if abs(denom)>1e-13:
                t=(a-b)/denom
                if 0<=t<=1:
                    best=max(best,min(a+t*(c-a),b+t*(d-b)))
    return best

def lifted_law(r,alpha):
    # At each valuation choose an optimal pair of classes mod 7, then
    # average uniformly over the unobserved digits.
    n=7**(r-1)
    law=[0.0]*n
    for i in range(r-1):
        lifts=7**(r-i-2)
        for c,w in [(1,1-alpha),(3,alpha)]:
            for sign in (-1,1):
                for t in range(lifts):
                    law[7**i*((sign*c+7*t)%(7*lifts))]+=w/(2*lifts*(r-1))
    return law

def main():
    check_kernel()
    a,b,c=[cos(2*pi*j/7) for j in (1,2,3)]
    x,y=a-b,b-c
    alpha=(x-y)/(3*x)
    optimum=7/(12*x)
    assert x>y>0.5 and 0<alpha<1
    assert isclose(independent_maximum(),optimum,abs_tol=1e-12)
    print(f"One step class, minimum separation {y:.9f}")
    print(f"Optimal weights for step classes 1,2,3: {1-alpha:.9f}, 0, {alpha:.9f}")
    print(f"Optimal gap {optimum:.9f}, all odd primes >= 11 bounded by 0.5")
    for r in (2,3,4,5):
        law=lifted_law(r,alpha)
        levels=[multipliers(7,1,r,law,j) for j in range(1,r)]
        if r==2:
            print("Normalized decay rates:", ', '.join(f"{1-h:.9f}" for h in sorted(levels[0],reverse=True)))
            assert all(isclose(v,t,abs_tol=1e-12) for v,t in zip(
                sorted(levels[0]),[-1/6-optimum,-1/6,-1/6+optimum]))
            # No angular contrast after averaging equally over nonzero frequencies.
            means=[sum(sum(w*cos(2*pi*((z*q*pow(s,-1,7))%7)/7) for z,w in enumerate(law))
                        for q in range(1,7))/6 for s in (1,2,4)]
            assert max(means)-min(means)<1e-12
        for levels_j in levels:
            assert isclose(separation(levels_j),optimum/(r-1),abs_tol=1e-12)
        print(f"Direction mod {7**r}, weakest gap {min(map(separation,levels)):.9f}")
    print("Prime   states   single-step-class gap")
    for p in (3,5,7,11,13,17,19,23,29,31):
        law=[0.0]*p
        law[1]=law[-1]=0.5
        delta=separation(multipliers(p,1,2,law,1))
        if p%4==1 or p==3:assert delta<1e-12
        if p>=11:assert delta<=4/(p-3)+1e-12
        assert separation(multipliers(p,2,2,law,1))<1e-12
        print(f"{p:5}   {p*(p*p-1)//2:6}   {delta:.9f}")
    check_crowding()

if __name__=="__main__":
    main()
