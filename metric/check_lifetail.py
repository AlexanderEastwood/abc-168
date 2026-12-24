"""Exact bounds for the limiting reflected trajectory in lifetail.md."""
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise SystemExit("Checks require assertions.")

# Radius and value grids. Auxiliary sums are rounded downward in each
# Horner step, including when the step ratio is negative.
D = 10**16
S = 10**32
N = 48
assert 6**N > S

def series_bound(y, mode):
    """Enclose A(y/(1-y)) or B(y) for y an integer in units of 1/D."""
    assert -56*D <= 100*y <= 56*D
    den = D-y if mode == "A" else D
    a, b = (2 if mode == "A" else -1)*y*y, 3*den*den
    assert abs(y) < den and 6*abs(a) <= b
    v = 0
    for i in reversed(range(N)):
        v = S//(2*i+1)+(a*v)//b
    v = (y*v)//den
    # The omitted tail is at most S*(1/6)^N/(1-1/6) < 2 units.
    # Rounding costs <= 2/(1-1/6) in Horner and <= 1 in final step.
    return v-6, v+6

def primitive(y):
    low, high = series_bound(y, "A")
    u, v = series_bound(y, "B")
    return low-v, high-u

def return_bounds(a, upper=False):
    y0, y1 = primitive(-a)
    lo, hi = 0, 33*D//100
    assert primitive(lo)[1] < y0 and primitive(hi)[0] > y1
    while hi-lo > 1:
        mid = (lo+hi)//2
        v0, v1 = primitive(mid)
        if v1 < y0:
            lo = mid
        elif v0 > y1:
            hi = mid
        else:
            raise ArithmeticError("Refine the value grid")
    return hi if upper else lo

def sqrt_bound(x):
    a = isqrt(x.numerator*S*S//x.denominator)
    return F(a,S), F(a+1,S)

def speed(y):
    return F(6*D*y,3*D**2+y*y)

def bvalue(y, high):
    return F(series_bound(y,"B")[high],S)

def down(x):
    return F((x*S).__floor__(),S)

def up(x):
    return -down(-x)

slow, shigh = sqrt_bound(F(2,3))
lo = 3*D-isqrt(6*D*D)-1
hi = lo+1
assert speed(lo) < 1 < speed(hi)
p0 = p1 = F(1)
total0 = total1 = F(0)
for i in range(1,51):
    nlo = return_bounds(lo)
    nhi = return_bounds(hi, True)
    assert 0 < nlo < nhi < lo
    t0 = 2*slow*(bvalue(lo,0)+bvalue(nlo,0))
    t1 = 2*shigh*(bvalue(hi,1)+bvalue(nhi,1))
    total0 = down(total0+p0*t0/(1+speed(hi)))
    total1 = up(total1+p1*t1/(1+speed(lo)))
    p0 = down(p0*(1-speed(nhi))/(1+speed(hi)))
    p1 = up(p1*(1-speed(nlo))/(1+speed(lo)))
    assert p1 >= p0 > 0
    lo, hi = nlo, nhi
    if i in (1,10,50):
        print("Return", i, "outgoing speed magnitude times 10^8 in",
              (int(speed(lo)*10**8), int(speed(hi)*10**8)+1))
remaining0 = p0*slow
remaining1 = p1*sqrt_bound(2/(3-speed(hi)**2))[1]
lower = 8*(1-total1-remaining1)
upper = 8*(1-total0-remaining0)
assert F(11927524,10**7) < lower < upper < F(11927525,10**7)
print("Certified weak-wave constant: 1.1927524 < C_infty < 1.1927525")

# Section 6. The peak of the leading envelope occurs at L=q_n*q_next.
# Check the adjacent minimizers and squared heights using integers.
weights = [1, 3]
for _ in range(100):
    weights.append(6*weights[-1]-weights[-2])
for stride, trace, gap in ((1, 6, 8), (2, 34, 288)):
    occupied = weights[stride::stride]
    assert occupied[0]**2 + 1 - trace*occupied[0] == -gap
    assert all(c+b == trace*a for b,a,c in zip(
        occupied, occupied[1:], occupied[2:]))
    for a,b in zip(occupied, occupied[1:]):
        assert all((q-a)*(q-b) >= 0 for q in occupied)
        assert (a+b)**2 == (2+trace)*a*b-gap
        assert min(F(q*q+a*b,q) for q in occupied) == a+b
        assert min(F(q*q+a*a,q) for q in occupied) == 2*a
    print("Pell stride", stride, "squared envelope peaks tend to", 2+trace)
for n in range(3,len(weights)-1,2):
    a,q,b = weights[n-1:n+2]
    assert a+b == 6*q and a*b == q*q+8
    assert (a+b)*q-a*b == 5*q*q-8 < 5*q*q
print("Odd insertions lie strictly above the even envelope:", len(range(3,len(weights)-1,2)))

# Section 7. Check the finite counterpart on the whole real L-axis.
# Use all possible pairs of supports with common extreme weights.
from itertools import combinations

def supporting_costs(S):
    return {q: min(F((b-q)*S[a]+(q-a)*S[b], b-a)
                   for a,b in combinations(S,2) if a <= q <= b) for q in grid}

def breakpoints(S):
    return {F(a*S[b]-b*S[a],b-a) for a,b in combinations(S,2)}

def minimum(S,L):
    return min((L+c)/q for q,c in S.items())

grid = weights[1:7]
count = 0
for i in range(16):
    first = {q:q*q for j,q in enumerate(grid)
             if j in (0,5) or i & (1 << j-1)}
    for k in range(16):
        second = {q:(q*q if j%2 else q*q*9)+q*(i-k)
                  for j,q in enumerate(grid) if j in (0,5) or k & (1 << j-1)}
        h1,h2 = map(supporting_costs,(first,second))
        gap = [(h1[q]-h2[q])/q for q in grid]
        signal = [minimum(first,L)-minimum(second,L)
                  for L in breakpoints(first) | breakpoints(second)]
        assert (min(gap),max(gap)) == (min(signal),max(signal))
        count += 1
for a,q,b in zip(weights,weights[1:],weights[2:]):
    assert (q-a)*(b-q) == 4*q*q-8
print("Exact finite envelope extrema and convex boundaries agree:", count, "pairs")
