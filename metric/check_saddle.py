"""Check the algebraic identities in saddle.md on rational local jets."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Use Python without -O.")


def test(Q, x, r, xxy, xyy):
    # The lower-case spatial indices stand for derivatives of Q.
    y = (2*r*r-3-Q*Q/2)/2
    a,b = 1+y,-x
    xy, yy = -r*a-Q*x/2, -r*b-Q*y/2
    xx = Q-yy
    yyy = y-xxy
    assert 3+Q*Q/2+2*y == 2*r*r
    assert xxy+yyy == y and xx+yy == Q
    assert Q*x/2+xy+r*a == Q*y/2+yy+r*b == 0
    # Jacobian A from half the Hessian and the two derivative terms.
    u = (x*x+Q*xx)/2+xxy-a*a/2+r*xy
    v = (x*y+Q*xy)/2+xyy-a*b/2+r*yy
    w = (x*y+Q*xy)/2+xyy-a*b/2-r*xx
    z = (y*y+Q*yy)/2+yyy-b*b/2-r*xy
    assert u+z == (Q*Q-1)/2 < 0
    assert v-w == r*Q
    for t in range(-2,3):
        L = t*(t+r)
        actual = (L-u)*(L-z)-(-Q*t-v)*(Q*t-w)
        assert actual == L**2 + (1+Q**2)*L/2 + (u*z-v*w)
    # Energy derivative with any rational velocity.
    p,h = F(2,13), F(-3,5)
    c = F(7,4)
    f,g = (Q*x/2+xy,Q*y/2+yy)
    P = f+c*a-c*p+Q*h
    H = g+c*b-c*h-Q*p
    assert f*p+g*h-p*P-h*H == c*(p*p+h*h-a*p-b*h)


count = 0
for jets in product((F(-1,2),F(0),F(1,3)), (F(-5),F(0),F(1)),
                    (F(1,4),F(1),F(3,2)), (F(-5),F(1)), (F(-2),F(0),F(1))):
    test(*jets)
    count += 1
print("Equilibrium jets, Jacobian identities and characteristic polynomials:", count)
print("Null constraint derivative and cancellation of the rotation term verified")

from math import factorial

labels = [3,17]
for _ in range(10):
    labels.append(6*labels[-1]-labels[-2])
for k in (3,5,7,9):
    a,c = [F(1,2)],[F(1)]
    for n in range(k+1):
        a.append((c[n]-sum(c[n-i]*a[i] for i in range(n+1))-(n==k))/(n+1))
        c.append((-a[n+1]-sum(c[i]*c[n+1-i] for i in range(1,n+1)))/2)
    m = [x*factorial(i) for i,x in enumerate(a)]
    q = labels[:k+2]
    b = []
    for j in q:
        p = [F(1)]
        for t in q:
            if j!=t:
                p = [(x-t*y)/(j-t) for x,y in zip([0]+p,p+[0])]
        b.append(sum(x*y for x,y in zip(m,p)))
    assert m == [sum(v*t**i for v,t in zip(b,q)) for i in range(k+2)]
    if k==3:
        assert m == [F(1,2),F(1,2),F(-5,8),1,-8]
        assert sum(map(abs,b)) < F(675,1000)
print("Degenerate escaping orbits of orders 3, 5, 7, 9 verified")
