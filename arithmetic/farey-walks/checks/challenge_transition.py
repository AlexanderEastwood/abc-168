"""Adversarial finite tests for the jump from three digits to four.

Only integers enter the certificates. Each n is specified by a consecutive
block of primes stopping when a lower bound on sum(1/p) reaches a preset
target. We never construct n, its graph, or the set of all words.

At three steps the second coordinate d = bc - 1 gives the two rare marks
-1 and +1 modulo each p. Under a uniform primitive vector the local counts
are p,p out of p^2-1. Under the walk they are 2p-1,p-1 out of p^2. The
sign-invariant events in (I,J) below give TV lower bounds by subtraction.

For the complementary upper bounds, factor out gamma = prod (1-r^2)(1-r),
r=1/p. At d nonzero there are p-1 or 2p-1 solutions (b,c), with one
possible first digit per solution. At d=0 the first coordinate is nonzero
and there are p words. Thus the stationary density after one common sign
average dominates gamma*(2^I+2^J)/2. Averaging every local sign separately
gives a distinct projection, with lower density gamma*(3/2)^(I+J). Integrate
the positive deficits of these minorants for rigorous upper bounds on TV.
The certificate uses no Poisson approximation. The alternate projection
is a further quotient so its distance never exceeds the true distance.

At four steps the exact local oriented counts out of p^4 at (x,d) are
p^2+1 for d nonzero, p*(p-1) for d=0 and x != 1, and p*(2p-1) at (1,0).
Indeed put t=ce-1 for digits a,b,c,e. Then d=bt-e, x=ad-t. When d != 0,
a ranges over every t. For t != 0 the (c,e) choices determine b, giving
p^2-(p-1) possibilities in all. At t=0 there are p choices for b and
(c,e) is fixed. When d=0, t=-x != 0, a is free and ce=1-x determines
the number of (c,e). Excluding both (1,0) and (-1,0) at every prime gives
a lower bound on the quotient TV. The product of the local oriented
overlaps gives an upper bound since min(prod a,prod b) >= prod min(a,b)
and projection contracts TV. The (1,0) count is the only one exceeding
the uniform mass, so the local overlap equals 1-(2p-1)/p^3+1/(p^2-1).
The no-exception probabilities at p are 1-2/(p^2-1) and 1-(3p-2)/p^3.
"""
from itertools import product
from collections import Counter
from math import isqrt

S = 10**40
CUT = 5  # retain 0..4 of each mark; discarded states can never re-enter


def require(cond):
    if not cond:
        raise ArithmeticError("a certificate failed")


def primes(limit):
    is_prime = bytearray(b"\x01") * (limit+1)
    for d in range(2, isqrt(limit)+1):
        if is_prime[d]:
            is_prime[d*d::d] = bytes((limit-d*d)//d+1)
    return [p for p in range(3,limit+1,2) if is_prime[p]]


def block(first, target100, candidates):
    chosen, lo = [], 0
    for p in candidates:
        if p < first:
            continue
        chosen.append(p)
        lo += S//p
        if lo >= S*target100//100:
            return chosen, lo
    raise ArithmeticError("sieve too short")


def advance(t, minus, plus, den):
    # DP entries are lower approximations in units of 1/S. A nonnegative
    # substochastic update does not amplify their total absolute error.
    # At most CUT^2 further units are lost per step by rounding down.
    rest = den - minus - plus
    out = []
    for i in range(CUT):
        for j in range(CUT):
            k = CUT*i+j
            v = t[k]*rest
            if i:
                v += t[k-CUT]*minus
            if j:
                v += t[k-1]*plus
            out.append(v//den)
    return out


def ceil_div(x,y):
    return -(-x//y)


def dec(x, upwards=False):
    places = 9
    unit = S//10**places
    q = ceil_div(x,unit) if upwards else x//unit
    return "%d.%09d" % divmod(q,10**places)


def bounds(lo,hi):
    require(0 <= lo <= hi <= 3*S)
    return "["+dec(lo)+", "+dec(hi,True)+"]"


def audit(first, target100, candidates):
    ps, alpha = block(first, target100, candidates)
    m = len(ps)
    u = w = [S] + [0]*(CUT*CUT-1)
    gamma = stationary = walk = overlap = S
    beta = 0
    # Directed decimal interval for the number of base-10 digits of n.
    sig_lo = sig_hi = S
    exponent = 0
    for p in ps:
        p2, p3 = p*p, p*p*p
        u = advance(u,p,p,p2-1)
        w = advance(w,2*p-1,p-1,p2)
        gamma = gamma*(p2-1)*(p-1)//p3
        beta += S//p2
        stationary = stationary*(p2-3)//(p2-1)
        walk = walk*(p3-3*p+2)//p3
        overlap = overlap*((p3-2*p+1)*(p2-1)+p3)//(p3*(p2-1))
        sig_lo *= p
        sig_hi *= p
        while sig_lo >= 10*S:
            sig_lo //= 10
            sig_hi = ceil_div(sig_hi,10)
            exponent += 1
    require(S <= sig_lo <= sig_hi < 10*S)
    # A discarded cell has a minorant >= 1 in both models. Rounding
    # gamma downward preserves the guarantees. Summing positive local
    # differences defines a symmetric witness since u is symmetric.
    require(gamma*(2**CUT+1) >= 2*S)
    require(gamma*3**CUT >= S*2**CUT)
    err = m*CUT*CUT
    lower, upper, independent = -err, err, err
    for i,j in product(range(CUT),repeat=2):
        k = i*CUT+j
        r = j*CUT+i
        require(u[k]==u[r])
        if 2*u[k] > w[k]+w[r]:
            lower += u[k]-w[k]
        upper += ceil_div(u[k]*max(0,2*S-gamma*(2**i+2**j)),2*S)
        independent += ceil_div(u[k]*max(0,S*2**(i+j)-gamma*3**(i+j)),S*2**(i+j))
    # Each product of probabilities loses < m units in total to flooring.
    d4lo, d4hi = stationary-walk-m, S-overlap
    require(0 < d4lo <= d4hi <= beta+m < lower <= upper)
    print("primes %d..%d | factors %d | modulus digits %d" %
          (ps[0],ps[-1],m,exponent+1))
    print("  alpha", bounds(alpha,alpha+m), "B", bounds(beta,beta+m))
    print("  D3", bounds(lower,upper), "D4", bounds(d4lo,d4hi))
    print("  independent local signs D3 <=",dec(independent,True),
          "| guaranteed gap >=",dec(max(0,lower-independent)))
    if first == 401:
        require(lower-independent > 7*(beta+m))
        require(lower > 23*S//100 and d4hi < S//2000)
    if first == 151:
        require(lower > S//4 and d4hi < S//500)


def audit_local():
    # Cross-check the four categories of stationary pairs and our local
    # probabilities directly from digits, with no formula for an endpoint.
    for p in (3,5,7,11,13):
        for length in (3,4):
            c = Counter()
            for word in product(range(p),repeat=length):
                x,d = 1,0
                for a in reversed(word):
                    x,d = (a*x-d)%p,x
                c[x,d] += 1
            require(len(c)==p*p-1)
            for (x,d),k in c.items():
                require(x or d)
                if length == 3:
                    want = p if not d else (2*p-1 if d==p-1 else p-1)
                else:
                    want = p*p+1 if d else p*(2*p-1 if x==1 else p-1)
                require(k==want)


def residue_control():
    # Keeping 3 as a divisor prevents D4 -> 0 even when n grows and
    # alpha diverges. At odd n divisible by 3 primitive vectors reduce
    # uniformly modulo 3 by CRT and equal fiber size. The sign quotient
    # and uniform digit law commute with reduction. Hence D4(n)>=D4(3).
    counts = Counter()
    for word in product(range(3),repeat=4):
        x,d = 1,0
        for a in reversed(word):
            x,d = (a*x-d)%3,x
        counts[min((x,d),(-x%3,-d%3))] += 1
    require(len(counts)==4)
    require(sum(abs(4*z-81) for z in counts.values())*108 == 2*4*81)
    print("retained factor 3 | ordered counts",sorted(counts.values()),
          "| every odd multiple has D4 >= 1/108")


if __name__ == "__main__":
    audit_local()
    candidates = primes(1500000)
    for a,t in ((401,81),(151,100),(41,125)):
        audit(a,t,candidates)
    residue_control()
    print("PASS")
