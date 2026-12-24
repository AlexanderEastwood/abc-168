"""Check the two-sided peak comparison and nondegenerate crossing."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Use without -O.")

for j in range(1,100):
    B,S,D=F(j,17),F(101-j,37),F(1+j*j,173)
    A=(S*B)**3/(54*D**2)
    v=S*B/(3*D)
    def G(x):
        return -A+S*B*x*x/2-D*x**3
    assert G(v)==0 and S*B*v-3*D*v*v==0
    assert S*B-6*D*v==-S*B and B*v*v/2>0
    assert G(-F(9,10)*v)>0
    for t in (F(i,10) for i in range(-20,21)):
        assert G(v*t)==-A*(t-1)**2*(2*t+1)
print("99 exact fold identities and 4059 factorizations passed")
