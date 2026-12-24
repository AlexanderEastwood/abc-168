"""Opposing real waves. All complex operations use small, exactly represented integers."""
from itertools import product

def dyad(x):
    return [[a*b for a in x] for b in x]

def pair(m, n):
    return sum(m[i][j]*n[j][i] for i,j in product(range(3),repeat=2))

def hessian(m,n,a,b):
    v = [[a*x+b*y for x,y in zip(r,s)] for r,s in zip(m,n)]
    return 2*pair(v,v)

M = dyad([1,1j,0])
C = dyad([1,-1j,0])
assert pair(M,M)==pair(C,C)==0 and pair(M,C)==4
count=0
# e^(i theta)=(p+iq)/d. Clear d^2 in the second amplitude.
for p,q,d in ((1,0,1),(3,4,5),(4,-3,5),(0,1,1),(-5,12,13)):
    assert p*p+q*q==d*d
    rotated = dyad([p+1j*q,q-1j*p,0])
    assert pair(rotated,rotated)==0
    for a,b in product(range(-4,5),repeat=2):
        z = hessian(M,rotated,-2*a,2*b)
        time = hessian(M,rotated,2*a,2*b)
        assert z==-time==-64*a*b*(p+1j*q)**2
        assert z.imag==-128*a*b*p*q
        assert hessian(M,rotated,-2*a,0)==hessian(M,rotated,0,2*b)==0
        count+=1
# At pi/4, rotation gives i times the conjugated dyad.
quarter = [[1j*t for t in row] for row in C]
assert hessian(M,quarter,-2,2)==-64j
print(count,"rational rotations and amplitude pairs, time and space readings verified")
print("45 degrees with unit amplitudes: imaginary spatial Hessian -64, separately zero")
