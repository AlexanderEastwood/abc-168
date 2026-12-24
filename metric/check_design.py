"""Rational interpolation, prescribed roots and menu margins."""
from fractions import Fraction as Q
from math import prod

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def value(a,x):
    return sum(c*x**j for j,c in enumerate(a))


def roots(nodes):
    a=[Q(1)]
    for x in nodes:
        a=[v-x*w for v,w in zip([Q(0)]+a,a+[Q(0)])]
    return a


def fit(nodes,values):
    m=len(nodes)
    a=[Q(0)]*m
    for j,x in enumerate(nodes):
        b=roots(nodes[:j]+nodes[j+1:])
        scale=values[j]/value(b,x)
        a=[u+v*scale for u,v in zip(a,b)]
    return a


count=0
for r in range(1,11):
    for rho in (Q(1),Q(1,2),Q(1,100)):
        menu=[rho*i/(2*r) for i in range(2*r+1)]
        for nodes in (menu[:-1],menu[1:],[rho]*(2*r)):
            c=roots(nodes)
            q=c[r:2*r]
            p=[q[i]-c[i] for i in range(r)]
            assert max(map(abs,p+q))<=2**(2*r+1)
            assert all(value(p,x)==value(q+q+[Q(1)],x) for x in nodes)
        xs=menu[:r]
        data=[Q((-1)**j,j+1) for j in range(r)]
        p=fit(xs,data)
        q=fit(xs,[(y-x**(2*r))/(1+x**r) for x,y in zip(xs,data)])
        delta=[value(q+q+[Q(1)],x)-value(p,x) for x in menu]
        assert delta[:r]==[0]*r
        weights=[1/prod(x-z for z in menu if x!=z) for x in menu]
        assert sum(w*v for w,v in zip(weights,delta))==1
        assert max(map(abs,delta[r:]))>=1/sum(map(abs,weights[r:]))
        count+=1

print("PASS",3*count,"prescribed-root aliases, including coinciding times")
print("PASS",count,"two-branch fits and interpolation margins for dimensions 1 through 10")
