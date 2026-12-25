"""Check the Galois and dimension arithmetic for finite-word exact matching."""
from fractions import Fraction as F
from math import isqrt,comb
from itertools import product

w='AAAASaaaaaSaSaaSAAASASAAASaaSaSaaaaaSAAAA'
D=1
M=[[int(i==j) for j in range(5)] for i in range(5)]
# Multiplication on the right by the root rotation, its inverse or S.
for ch in w*4:
    if ch=='S':
        M=[list(reversed(r)) for r in M]
        continue
    a={'A':1,'a':-1}[ch]
    M=[[85*x+204*a*y,85*y-204*a*x,195*z+104*a*h,
        195*h-104*a*z,221*b] for x,y,z,h,b in M]
    D*=221
assert all(sum(M[i][k]*M[j][k] for k in range(5))==D*D*int(i==j)
           for i,j in product(range(5),repeat=2))
s=sum(M[i][i] for i in range(5))-D
r=sum(M[i][j]*M[j][i] for i,j in product(range(5),repeat=2))+3*D*D
assert (s*s-r)%2==0
p=(s*s-r)//2
L=s*s-4*p
T=(4*D*D+p)**2-4*D*D*s*s
assert s%D
for a in [L,T,L*T]:
    assert a>0 and isqrt(a)**2<a<(isqrt(a)+1)**2
print("The sum of the two cosine traces is nonintegral.")
print("L, T and LT are positive nonsquares.")

# Multiplicities at fixed sectors and the independent-spin concentration bound.
def f(n,j,k):
    return F(comb(n,n//2+j)*comb(n,n//2+k),4**n)
spin_ratio=max(f(2,j,k)/f(4,j,k) for j,k in product(range(-1,2),repeat=2))
assert spin_ratio==F(16,9)
concentration=F(comb(4,2),16)
assert concentration**2==F(9,64)>concentration/4
source=F(1,7)*F(1,4)
target=(F(1,512)+F(511,512*49))*concentration**2
assert source/target==F(512,45)==F(32,5)*spin_ratio
print("Exact matching requires and admits workspace ratio 512/45.")
