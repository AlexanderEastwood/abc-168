"""Rational certificate for a finite gravitational readout at rho=1."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_gravity import (data, bases, lh, h, wi, add, scale, mul, inner, transpose,
                          inv, trace, col, eye, dot, det, test_exact_acceleration)
from check_probe import gauge, vi
from check_beam import lin


def diff(a,b):
    return add(a,scale(-1,b))


def combination(matrices, coefficients):
    return add(*(scale(c,m) for m,c in zip(matrices,coefficients)))


def sqrt_upper(x):
    assert x >= 0
    return Q(isqrt(int(10**6*x))+1,1000)


def gram_op(C):
    return [[trace(mul(a,b)) for a in C] for b in C]


def pd(a):
    return all(det([row[:i] for row in a[:i]]) > 0 for i in (1,2,3))


def op_bound(g):
    # Leading principal minors give an upper bound for sqrt(lambda_max).
    lo,hi = 0,1
    while not pd(diff(scale(Q(hi,1000)**2,eye(3)),g)):
        hi *= 2
    while hi-lo > 1:
        k=(lo+hi)//2
        if pd(diff(scale(Q(k,1000)**2,eye(3)),g)):
            hi=k
        else:
            lo=k
    return Q(hi,1000)


def main():
    U,t,outs = data(1)
    l = bases[0]
    I = eye(12)
    # Operators act on paired (covariant) gauge components, metric wi.
    def term(A,B):
        return mul(A,vi,transpose(B),wi)
    H = [col([dot(z,lin((1j,g))) for z in gauge]) for g in h]
    assert [[inner(i,wi,j) for i in H] for j in H] == scale(2,eye(3))
    def proj(a,b):
        return scale(Q(1,2),mul(a,transpose(b),wi))
    panel = add(*(proj(a,a) for a in H))
    fixed = add(term(lh[0],lh[0]),scale(4,proj(H[0],H[0])))
    for i,a in enumerate(lh):
        for j,b in enumerate(lh):
            both = add(term(a,b),term(b,a),scale(4,add(proj(H[i],H[j]),proj(H[j],H[i]))))
            assert both == scale(2*int(i==j),fixed)
    C = [add(term(l,b),term(b,l)) for b in lh]
    assert pd(diff(scale(100,eye(3)),gram_op(C)))
    base = add(mul(l,U,transpose(l),wi),term(lh[0],lh[0]))
    for s in (8,16):
        d = Q(1,s*s)
        R = inv(add(I,scale(d,base)))
        v = [mul(R,a) for a in outs]
        y=v[0]
        M=[[inner(y,wi,mul(c,a)) for c in C] for a in v]
        vectors = [combination(v,row) for row in inv(M)]
        assert [[inner(y,wi,mul(c,u)) for c in C] for u in vectors] == eye(3)
        def bounds(u):
            panel_norm = sqrt_upper(inner(u,wi,mul(panel,u)))
            q = [mul(c,u) for c in C]
            return panel_norm, op_bound([[inner(a,wi,b) for a in q] for b in q])+4*panel_norm
        p,a=bounds(y)
        errors=[]
        for u in vectors:
            q,b=bounds(u)
            errors.append(4*p*q+d*a*b*(2+14*d))
        bound = sqrt_upper(sum(e*e for e in errors))
        assert bound < (Q(92,100) if s==8 else Q(25,100))
        print("s =",s,"preconditioned Lipschitz error below",bound)
        # One off-axis hidden setting, using the exact acceleration readout.
        n = [Q(2,3),Q(-1,3),Q(2,3)]
        observed = test_exact_acceleration(1,s,n)
        ref = [inner(t,wi,mul(base,R,b)) for b in outs]
        processed = col([x-y for x,y in zip(observed,ref)])
        estimate = mul(inv(M),processed)
        g = combination(lh,n)
        full = add(l,g)
        K = mul(full,U,transpose(full),wi)
        delta = diff(K,base)
        G = inv(add(I,scale(d,K)))
        for u,val in zip(vectors,estimate):
            assert val[0] == inner(y,wi,mul(delta,u))-d*inner(mul(delta,y),wi,mul(G,delta,u))
    print("Projection identities, finite resolvent remainder and normalized rows verified")
    print("PASS")


if __name__ == '__main__':
    main()
