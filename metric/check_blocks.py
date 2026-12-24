"""Checks for metric/blocks.md. All operations use rational numbers."""
from fractions import Fraction as F
from itertools import product
from random import Random

if not __debug__:
    raise RuntimeError("Use Python without -O.")

rng=Random(168)
def integer():
    return F(rng.randint(1,8))

def bracket(i,j,k):
    if i==j or i==k or j==k:
        return 0
    return 2 if (j-i)%3==1 else -2

n=0
for trial in range(256):
    a,b,c=[integer() for i in range(3)]
    u,dv=integer(),integer()
    # Lie derivative of the spatial metric by a shift u E_1/a.
    h=[a*a,b*b,c*c]
    L=[[-u/a*(bracket(0,i,j)*h[j]+bracket(0,j,i)*h[i])
        for j in range(3)] for i in range(3)]
    eta=2*(b*b-c*c)/(a*b*c)
    assert L[1][2]==eta*b*c*u
    vel=[[0,0,0],[0,0,b*c*dv],[0,b*c*dv,0]]
    K=[[(vel[i][j]-L[i][j])/2 for j in range(3)] for i in range(3)]
    norm=sum(K[i][j]**2/(h[i]*h[j]) for i,j in product(range(3),repeat=2))
    assert all(K[i][i]==0 for i in range(3))
    assert 2*norm==(dv-eta*u)**2

    # Vary only the shift. In an orthonormal frame the new normal
    # velocity is X0 - u X1. Evaluate all three squared areas.
    x0,x1,x2,x3,k,s,y=[integer() for i in range(7)]
    def matter(t):
        speed2=x0*x0+t*t*x1*x1
        gram=speed2*(x1*x1+x2*x2+x3*x3)-t*t*x1**4
        return k*(s*speed2+y*gram)
    M=2*k*x1*x1*(s+y*(x2*x2+x3*x3))
    assert 2*(matter(u)-matter(0))==M*u*u

    p,r,d=[integer() for i in range(3)]
    det=p*d-r*r
    if det:
        N=M+d/det
        swapped=-2*k*x0*x0*(s+y*(x2*x2+x3*x3))
        assert (d+M*det)-(d+swapped*det)==2*k*(x1*x1+x0*x0)*(s+y*(x2*x2+x3*x3))*det
        if eta**2+N:
            z=eta*dv/(eta**2+N)
            assert (dv-eta*z)**2+N*z*z==dv**2*N/(eta**2+N)
            n+=1
print("Shift, shear and matter kinetic coefficients: 256 exact trials")
print("Invertible trials for elimination and axis exchange:",n)
