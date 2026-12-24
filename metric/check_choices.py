"""Exact local slope identities and examples of the chart and selection steps."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def G(t,b,K,lam,L,J,m,r):
    p = lam*(t*t+4*b*t-8*b*b)/3+t-2*b-K/2
    return (t-b)*p + m*r**3+J*t*t*(t-b)/(t+L)


count=0
for beta,nu,K,lam,L,m,r in product((Q(0),Q(1,3),Q(-1,3)),
                                   (Q(0),Q(4),Q(-4)),
                                   (Q(1,2),Q(1)), (Q(0),Q(1,4)),
                                   (Q(0),Q(7,5)), (Q(0),Q(3)),
                                   (Q(1),Q(5,4))):
    b,J=beta**2,nu**2
    t=b+r*r
    assert G(t,b,K,lam,L,Q(0),m,r)>0
    g = G(t,b,K,lam,L,J,m,r)
    z = Q(1,256)
    g1=G(t,b,K,lam,L,J,m+z,r)
    assert (g1-g)/z == r**3 > 0
    assert 0<t*t/(4*(t+L)*g1)<t*t/(4*(t+L)*g)
    count+=1
print("PASS",count,"mass slopes including zero twist and zero momentum")

# Example singular level H=(y-x^2)^k in two free coordinates.
# After substitution y=x^2+u, its (k-1)-st y derivative has
# a regular zero and leaves the first coordinate free.
for k in range(1,13):
    co=[Q(0)]*k+[Q(1)]
    for j in range(k-1):
        assert co[0]==co[1]==0
        co=[i*a for i,a in enumerate(co)][1:]
    assert co[0]==0 and co[1]!=0
print("PASS 12 singular levels reduced to regular charts")

# Iterated deletion of finite collision sets, with every test including
# the current interval's midpoint. The new compact subinterval avoids
# all earlier sets too. This is an example with rational roots.
lo,hi=Q(1,4),Q(3,4)
seen=set()
for j in range(1,61):
    mid=(lo+hi)/2
    roots={lo,mid,hi,Q(3,8),Q(1,2)}
    seen.update(roots)
    cut=max(z for z in roots if z<mid)
    p,q=(3*cut+mid)/4,(cut+3*mid)/4
    assert lo<p<q<hi and q-p<=Q(1,2**j)
    assert all(z<p or z>q for z in seen)
    lo,hi=p,q
print("PASS 60 nested intervals avoiding previous and current collisions")
