"""Algebra and counting checks for family.md, using exact arithmetic."""
from fractions import Fraction as F
from itertools import product
from math import comb

if not __debug__:
    raise RuntimeError("Use Python without -O.")

def bound(j):
    return comb(j//2+4,4)+comb(j//2+2,4)

for j in range(15):
    terms=[p for p in product(range(j+1),repeat=4)
           if sum(p)<=j and len({a%2 for a in p})==1]
    assert len(terms)==bound(j)
print("Monomials fixed by every two-sign flip counted through degree 14")

# Multiplication by r+s sqrt2+u sqrt3+v sqrt6 in the indicated basis.
# Norm to Q(sqrt2) followed by the conjugation sqrt2 -> -sqrt2.
def norm(p):
    r,s,u,v=p
    a=r*r+2*s*s-3*(u*u+2*v*v)
    b=2*r*s-6*u*v
    return a*a-2*b*b

assert all(norm(p) for p in product(range(-5,6),repeat=4) if any(p))
print("Nonzero exponent differences on the integer box of radius 5")

tests=0
for x0,x1,x2,x3,a,b,c in product((1,2,3),repeat=7):
    A=a*c-b*b
    if not A:
        continue
    K=2*(1+x2*x2+x3*x3)
    def vals(q):
        f=c+q*K*A
        return f,x2*x2*x3*x3*f+4*q*(x2*x2-x3*x3)**2*A
    f,g=vals(x1*x1)
    h,i=vals(-x0*x0)
    assert f-h==(x0*x0+x1*x1)*K*A
    assert g-i==(x0*x0+x1*x1)*A*(x2*x2*x3*x3*K+4*(x2*x2-x3*x3)**2)
    eta=F(2*x1*(x3*x3-x2*x2),x2*x3)
    N=K*x1*x1+F(c,A)
    assert f==N*A and g==(eta*eta+N)*x2*x2*x3*x3*A
    tests+=1
print("Axis exchange and fixed latitude:",tests,"tests")
for d in (0,2,4,6):
    print("Sufficient count at degree",d,":",
          max(bound(8*d),sum(bound(2*d+j) for j in (0,4,8))-2))
