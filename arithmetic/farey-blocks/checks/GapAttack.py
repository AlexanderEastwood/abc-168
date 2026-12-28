"""Independent exact attempt to falsify the small-size exclusion.

Run python3 -IB -S GapAttack.py. Standard library only. Endpoint checks use
integer arithmetic from the two original tents. Fractions handle envelopes.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import prod, isqrt, lcm

A,ROOT=F(19,2),F(264743569,22645020)
P,Q=(19,37,41,43,47),(23,29,31,37,41)
PAIRS={(19,23),(19,29),(19,31)}
EXCEPTIONS={(13,),(17,)} | PAIRS
ARMS=((7,11),(11,7))


def check(ok,detail):
    if not ok:
        raise ArithmeticError(detail)


def primes(upper):
    return tuple(p for p in range(13,upper+1) if all(p%d for d in range(2,isqrt(p)+1)))


def budget(ps):
    return F(prod((p-1)**2*(p+1) for p in ps),prod(p**3 for p in ps))


def denom(p,q):
    return (p**6-p**4)*(q*q-1)*2*p*(p-1)


C=lcm(*(denom(p,q) for p,q in ARMS))


def num(p,n,d):
    # 2p(p-1)d times the tent at z=12, t=n/d.
    return max(0,min((p-1)**2*(24*d-19*n),(21*p-19)*n-24*(p-1)*d))


def arm(p,q,n,d):
    return (C//denom(p,q))*(q*(q-3)*num(p,n,d)+num(p,q*n,(q-1)*d))


def scaled(n,d):
    return arm(7,11,n,d)-arm(11,7,n,d)


def J(t):
    return F(scaled(t.numerator,t.denominator),C*t.denominator)


def mean(ps,f,s=F(1)):
    if not ps:
        return f(s)
    p=ps[0]
    return (p*(p-3)*mean(ps[1:],f,s)+(p-1)*mean(ps[1:],f,s*F(p,p-1)))/(p*p-2*p-1)


@lru_cache(None)
def atom(selected):
    return scaled(prod(selected),prod(p-1 for p in selected))


def integer_endpoint(ps):
    # Each selected atom's factor (p-1) is absorbed into the tent numerator.
    def accumulate(i,selected):
        if i==len(ps):
            return atom(selected)
        p=ps[i]
        return p*(p-3)*accumulate(i+1,selected)+accumulate(i+1,selected+(p,))
    return F(accumulate(0,()),C*prod(p*p-2*p-1 for p in ps))


def envelope(fixed,t):
    # Clamp the projected variable only after averaging the fixed prefix.
    shifts=(F(1),F(19,18)) if fixed else (F(1),)
    grid={F(1),t}
    for p,q in ARMS:
        for scale in (F(1),F(q,q-1)):
            for v in (A,A+F(1,p-1),A+F(p,p-1)):
                for s in shifts:
                    knot=12/(scale*v*s)
                    if 1<=knot<=t:
                        grid.add(knot)
    return max(mean(fixed,J,x) for x in grid)


def two_cases():
    w=F(19,24)
    for ps,k in [(P,1),(Q,0)]:
        g=integer_endpoint(ps)
        fixed,tail=ps[:k],ps[k:]
        bound=mean(tail,lambda t:envelope(fixed,t))
        check(g==mean(ps,J) and g<=bound<0,(ps,g,bound))
        # Strictly positive score slack for the entire dominated family.
        check(w<budget(ps)<1,(ps,budget(ps)))
        print(ps,"floor",budget(ps),"endpoint x 10^9",10**9*g)
        print("  exact increasing upper envelope x 10^9",10**9*bound)
    bad=mean(P,lambda t:envelope((),t))
    check(bad>0,"loose dominance control")
    print("  loose envelope moving 19 too, x 10^9",10**9*bad)
    check(budget((37,))<ROOT/12<budget((41,)),"large floor edge")
    check(ROOT**2/12>F(56,5) and ROOT+(12-ROOT)/38<F(176,15),"central window")
    print("Upper score 12 times the floors at 37 and 41 straddles the root.")


def finite_attack():
    # Check all sets through five in a finite range with no assumed first-prime cases.
    pool=primes(101)
    check(pool[:10]==(13,17,19,23,29,31,37,41,43,47),"prime list")
    found=set()
    rows=0
    for n in range(1,6):
        eligible=blocked=vacuous=0
        top=None
        for ps in combinations(pool,n):
            rows+=1
            g=integer_endpoint(ps)
            check(g!=0,("exact endpoint zero",ps))
            prior=any(set(s)<set(ps) for s in found)
            if g>0:
                blocked+=1
                if not prior:
                    found.add(ps)
            else:
                check(not prior,("negative superblock of a blocker",ps))
            if budget(ps)<=F(19,24):
                vacuous+=1
                check(prior or ps in EXCEPTIONS,("new vacuous obstruction",ps))
            if not any(set(s)<=set(ps) for s in EXCEPTIONS):
                eligible+=1
                check(g<0 and budget(ps)>F(19,24),("eligible exception",ps))
                if top is None or g>top[0]:
                    top=g,ps
        print("  size",n,"eligible",eligible,"positive",blocked,"insufficient room",vacuous)
        print("    largest eligible endpoint x 10^9",top[1],top[0]*10**9)
    check(found==EXCEPTIONS,found)
    print("Checked",rows,"blocks on",len(pool),"primes from 13 to 101.")
    print("Minimal positive endpoint cases",sorted(found,key=lambda s:(len(s),s)))


def controls():
    for p in (13,17,19,23):
        v=integer_endpoint((p,))
        check((v>0)==(p<19),("singleton",p,v))
    for q in (23,29,31,37,41,43):
        v=integer_endpoint((19,q))
        check((v>0)==(q<37),("pair",q,v))
    small,large=integer_endpoint((47,)),integer_endpoint((53,))
    check(small<large<0,"raw prime substitution control")
    print("Substituting 53 for 47 raises the raw endpoint x 10^9 by",(large-small)*10**9)
    seed=(23,29,31,37,41,127,263,1319,12239,344371)
    for n,last in enumerate((43,131,269,1321,12241,10000019),6):
        ps=seed[:n-1]+(last,)
        check(budget(ps)>F(19,24) and integer_endpoint(ps)>0,("upper example",ps))
        check(all(integer_endpoint(tuple(q for q in ps if p!=q))<0 for p in ps),
              ("deletion failure",ps))
    print("Examples of sizes 6 through 11 pass every single deletion.")
    # Exhaustion of score room on a larger block is a separate mechanism.
    ps=tuple(p for p in primes(67) if p>=29)
    check(integer_endpoint(ps)<0 and 12*budget(ps)<A,"negative endpoint without pre-score room")
    print("Negative control",ps,"negative endpoint but no reversal, 12F =",12*budget(ps))
    # Very large primes pass the floor threshold for the near-root branch.
    large=(10007,10009,10037,10039,10061)
    check(all(all(p%d for d in range(2,isqrt(p)+1)) for p in large),"large prime list")
    check(integer_endpoint(large)<0 and 12*budget(large)>ROOT,"large floor branch")
    print("Large-floor control",large,"negative endpoint, near-12 pre-score above root.")
    check(12*budget((23,))<ROOT,"nested score")
    print("Common witness ruled out for both 29 and 23*29.")


if __name__=="__main__":
    two_cases()
    finite_attack()
    controls()
    print("PASS")
