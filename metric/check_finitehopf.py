"""Finite target rotations, jet count and interpolation for finitehopf.md."""
from fractions import Fraction as Q
from math import comb, factorial, prod
from itertools import permutations, product

if not __debug__:
    raise RuntimeError("Use Python without -O.")

def dot(x,y):
    return sum(u*v for u,v in zip(x,y))

def sub(x,y):
    return tuple(u-v for u,v in zip(x,y))

def rotate(x,j):
    return x[j:]+x[:j]

# A cyclic orbit, interpolating all four tangent derivatives exactly.
p=(1,0,0,0,0)
orbit=[rotate(p,j) for j in range(5)]
def f_pair(x,v):
    g,h=1,0
    for w in orbit[1:]:
        dx,dp=sub(x,w),sub(p,w)
        val=Q(dot(dx,dx),dot(dp,dp))
        slope=Q(2*dot(dx,v),dot(dp,dp))
        g,h=g*val,h*val+g*slope
    return g,h

def phi_pair(x,v,i):
    val,slope=0,0
    for j in range(5):
        y,z=rotate(x,j),rotate(v,j)
        g,h=f_pair(y,z)
        val+=g*y[i]
        slope+=h*y[i]+g*z[i]
    return val,slope

for k in range(5):
    for i,j in product(range(1,5),repeat=2):
        assert phi_pair(rotate(p,k),rotate(orbit[-j],k),i)==(0,int(i==j))
print("All 80 derivative tests for the cyclic orbit passed")

def sign(s):
    return (-1)**sum(a>b for i,a in enumerate(s) for b in s[i+1:])

def powers(y):
    return tuple(sum(v**(2*i) for v in y) for i in range(1,6))

# Homogeneous power sums allow unnormalized coordinates.
y=(1,2,3,4,5)
count=0
for perm in permutations(range(5)):
    for s in product((-1,1),repeat=5):
        if prod(s)*sign(perm)==1:
            x=tuple(s[j]*y[perm[j]] for j in range(5))
            assert powers(x)==powers(y)
            count+=1
assert count==1920
der=[[2*i*v**(2*i-1) for v in y] for i in range(1,6)]
det=sum(sign(s)*prod(row[k] for row,k in zip(der,s)) for s in permutations(range(5)))
assert det==2**5*factorial(5)*prod(y)*prod(
    y[j]**2-y[i]**2 for j in range(5) for i in range(j))
assert det
print("All 1920 signed rotations and a full-rank power-sum derivative verified")

def sizes(n):
    return 10*(comb(n+6,3)+comb(n+5,3)),comb(n+4,4)
assert sizes(84)==(2310440,2331890)
assert all(d>=m for d,m in map(sizes,range(84)))
assert sizes(84)[0]<sizes(84)[1]
print("Dimension excess at degree 84:",sizes(84)[1]-sizes(84)[0])

coef={91:92,92:-91}
assert sum(coef.values())==1 and sum(j*v for j,v in coef.items())==0
assert min(coef)-3>84+3
# Each k-fold forward difference on x^k at zero gives k! for unit step.
for k in range(85):
    assert sum((-1)**(k-i)*comb(k,i)*i**k for i in range(k+1))==factorial(k)
print("Shift interpolation, order gap and 85 finite difference identities verified")
