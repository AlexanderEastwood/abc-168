"""Rational local-coordinate and collapsed divided-difference checks."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import prod

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

K, L = Q(625,464), Q(7,5)
left = Q(0), Q(52497,1856), Q(0)
right = Q(1,10), Q(25881,928), Q(3969,2320)

def jet(b,J,U):
    # G(1+x) = (q+x)*(1+x-2b-K/2)+U*q*(1+x/q)^(3/2)
    #          +J*(q+x)*(1+x)^2/(1+x+L).
    q, d = 1-b, 1+L
    J0, J1, J2 = 1/d, 2/d-1/d**2, 1/d-2/d**2+1/d**3
    return (q*(1-2*b-K/2+U+J*J0), 1-2*b-K/2+q+3*U/2+J*(J0+q*J1),
            1+3*U/(8*q)+J*(J1+q*J2))

def deriv(params,i):
    # G coefficients are affine in J and U. After multiplication by 1-b
    # they are polynomial in b of degree at most three.
    def calc(j):
        p = list(params)
        p[i] += Q(j,13)
        return tuple((1-p[0])*a for a in jet(*p))
    derivative = [13*(a-8*b+8*c-d)/12 for a,b,c,d in
                  zip(calc(-2),calc(-1),calc(1),calc(2))]
    return tuple((a+(i==0)*b)/(1-params[0])
                 for a,b in zip(derivative,jet(*params)))

def determinant(params):
    a,b,c = deriv(params,0)
    d,e,f = deriv(params,1)
    g,h,i = deriv(params,2)
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

assert jet(*left) == jet(*right)
assert determinant(left) == -Q(159685,178176)
assert determinant(right) == Q(1866265,2138112)
print("PASS two intersecting regular jet charts and both exact determinants")

def divided(xs,n):
    j = len(xs)-1
    if j>n:
        return Q(0)
    return sum((prod(c) for c in combinations_with_replacement(xs,n-j)),Q(0))

count=0
for xs in combinations_with_replacement([Q(0),Q(1,6),Q(1,3)],5):
    points=(Q(0),)+xs
    for n in range(10):
        for j in range(1,6):
            if points[j]:
                assert divided(points[:j+1],n)==(
                    divided(points[1:j+1],n)-divided(points[:j],n))/points[j]
            else:
                assert divided(points[:j+1],n)==(j==n)
            x=points[j]
            assert sum(divided(points[:i+1],n)*prod(x-y for y in points[:i])
                       for i in range(j+1))==x**n
            count+=1
print("PASS",count,"Newton interpolation and repeated-node identities")
