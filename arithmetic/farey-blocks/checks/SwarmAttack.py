"""Exact independent secant and endpoint audit. Run python3 -IB -S SwarmAttack.py.
Uses no project imports and no subset table. The interval test can collapse
a whole branch whenever all remaining multipliers use one affine piece.
"""
from fractions import Fraction as F
from math import isqrt, prod

root=F(264743569,22645020)
lo=F(2999999,250000)
eps=F(1,5000000)
P=(23,29,31,37,41,127,263,1319,12239,344371)

def check(ok, why):
    if not ok:
        raise ArithmeticError(why)

def w(p):
    return F(p,p-1)

def mu(p):
    return F(p-1,p*p-2*p-1)

def mean(p):
    return 1+F(1,p*p-2*p-1)

def arm(p,q,z):
    def tent(t):
        a=F(19,2)*t
        return max(F(0),min((z-a)*(p-1),a+w(p)*t-z))/p
    return (q*(q-3)*tent(1)+(q-1)*tent(w(q)))/((q*q-1)*(p**6-p**4))

def K(z):
    return arm(7,11,z)-arm(11,7,z)

def pieces():
    knots={F(12)}
    for p,q in ((7,11),(11,7)):
        for scale in (1,w(q)):
            for off in (0,F(1,p-1),w(p)):
                x=(F(19,2)+off)*scale
                if F(29,3)<=x<12:
                    knots.add(x)
    L=sorted(knots)
    check(len(L)==9 and L[0]==F(29,3),"affine coverage")
    for a,b in zip(L,L[1:]):
        C=(K(a)-K(b))/(b-a)
        A=K(a)+C*a
        check(-C*10**9 <= (-96 if b<=F(176,15) else 7),"secant failure")
        yield a,b,A,C

segments=tuple(pieces())

def line(ps,scale=F(1),low=lo):
    # Return A,C,k certifying normalized G(z)=A-C*z on [low,12]
    # from k terminal regions, which may each group many multiplier choices.
    v=scale*prod(map(w,ps))
    for a,b,A,C in segments:
        if a*v<=low and 12<=b*scale:
            return A*scale*prod(map(mean,ps)),C,1
    check(ps,("piece boundary",scale,low))
    p=ps[0]
    a,c,k=line(ps[1:],scale,low)
    b,d,j=line(ps[1:],scale*w(p),low)
    return a+mu(p)*(b-a),c+mu(p)*(d-c),k+j

def width(ps):
    return prod(1-F(1,p) for p in ps)

def check_base(ps):
    check(all(p>11 and all(p%d for d in range(2,isqrt(p)+1)) for p in ps),"primality")
    check(len(set(ps))==len(ps) and {23,29}<=set(ps),"support")
    check(width(ps)*(1-eps)>F(827,1000),"rescaled lower boundary")
    check(width(ps)*prod(1-F(1,p*p) for p in ps)*(1-2*eps)>F(19,24),"score condition")

def main():
    U=(1-mu(23))*(1-mu(29))
    s=7*U-96*(1-U)
    check(s<0 and 12/w(29)<F(176,15) and root*F(827,1000)>F(29,3),"pair secants")
    print("Normalized slope upper bound from 23 and 29 alone, x 10^9",s)
    print("Smallest safe inverse multiplier",F(29,3)/root,"< 827/1000.")
    # A one-prime analogue is false near the right endpoint.
    def f23(z):
        return (1-mu(23))*K(z)+mu(23)*w(23)*K(z/w(23))
    bad=f23(12)-f23(F(1199,100))
    check(bad>0,"negative control failed")
    print("Single-prime counterexample, G23(12)-G23(11.99) =",bad)
    for j,q in enumerate((43,131,269,1321,12241),5):
        ps=P[:j]+(q,)
        check_base(ps)
        A,C,k=line(ps,low=F(12))
        check(A>12*C,("sign",ps))
        for r in ps:
            a,c,_=line(tuple(p for p in ps if p!=r),low=F(12))
            check(a<12*c,("deletion",ps,r))
        print("Size",j+1,"positive endpoint, all deletions negative,",k,"terminal regions.")
    check_base(P)
    check(max(P)<10**7 and width(P)>=F(83,100),"prefix width")
    check(width(P)*prod(1-F(1,p*p) for p in P)>=F(82,100),"prefix floor")
    check(12*F(22,23)*(1-F(1,23**2))<root,"common starting factor")
    check(lo<=12*(1-F(3,2)*eps),"shift range")
    print("Prefix width, density, shift range and common-factor obstruction pass.")
    A,C,k=line(P)
    check(0<A<12*C and lo<12*(1-eps),"seed interval")
    tau=12*C/A-1
    check(mean(53000000)-1<tau<mean(52000000)-1,"initial threshold")
    print("Seed interval",lo,"to 12,",k,"terminal regions for 1024 choices.")
    print("Seed threshold residual",tau)
    for r in P:
        a,c,_=line(tuple(p for p in P if p!=r))
        check(0<a<12*c*(1-2*eps**2),("tail deletion",r))
    print("All ten seed deletions stay negative throughout the allowed tail budget.")
    # Adversarial limiting step for infinitely many choices.
    L=10**7
    lower=1-F(2,L)-F(1,L**2)
    check(lower/F(5,4)**2>F(63,100) and lower/F(8,5)**2>F(37,100),"growth")
    check(F(5,4)**2<F(8,5),"final crossing")
    check(F(1,L)+F(1,52000000)/(1-F(5,8))<eps,"tail budget")
    check(F(1,L)+F(3,52000000)<eps,"inductive budget")
    print("Postponement and crossing inequalities pass for all thresholds at least 10^7.")
    # One concrete block of size 20. Verify it by direct endpoint and
    # deletion tests without an exchange argument or any prime oracle.
    Q=(65640889,109401881,182336489,303894167,506490407,844150823,
       1406918039,2344863523,3908105899,3908105909)
    check_base(P+Q)
    check(min(Q)>L and sum(F(1,q) for q in Q)<eps,"size 20 budget")
    for omit in (None,)+P+Q:
        prefix=tuple(p for p in P if p!=omit)
        added=tuple(q for q in Q if q!=omit)
        a,c,_=line(prefix)
        value=a*prod(map(mean,added))-12*c
        check(value>0 if omit is None else value<0,("size 20",omit))
    print("Size 20 verified, including all twenty deletions. Added primes",Q)
    print("PASS")

if __name__=="__main__":
    main()
