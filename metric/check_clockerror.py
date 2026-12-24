"""Cubic polar coefficient and witness, with integer or rational arithmetic."""
from fractions import Fraction as F
from itertools import product


def pauli(v):
    x,y,z=v
    return z,x-1j*y,x+1j*y,-z


def times(A,B):
    return tuple(sum(A[2*i+k]*B[2*k+j] for k in range(2))
                 for i,j in product(range(2),repeat=2))


def cross(a,b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


def polar():
    vs=list(product(range(-1,2),repeat=3))
    for m,r in product(vs,repeat=2):
        X,Y=pauli(m),pauli(r)
        XX=times(X,X)
        assert XX[0]==XX[3] and XX[1]==XX[2]==0
        # Third derivative with an arbitrary Hermitian second generator derivative.
        a,b,c,d=(w+2*x+y+z for w,x,y,z in zip(pauli((2,-3,4)),times(Y,X),
                                                times(X,Y),times(XX,X)))
        diff=(a-a.conjugate(),b-c.conjugate(),c-b.conjugate(),d-d.conjugate())
        assert diff==tuple(-2j*f for f in pauli(cross(m,r)))
    print("729 Pauli pairs: the cubic polar term has the stated sign and factor")


def witness():
    for i,j,k in product(range(1,11),repeat=3):
        t,h,z=F(i,12),F(j,15),F(k,11)
        a,b=(1+t*t)/(1-t*t),2*t/(1-t*t)
        c,d=(1-h*h)/(1+h*h),2*h/(1+h*h)
        v,l=(1-z*z)/(1+z*z),2*z/(1+z*z)
        # n along the third axis and l-axis (0,v,l), with cross product (v,0,0).
        x0,x2=1/a,-b/a
        assert x0*x0+x2*x2==1
        assert a*a+b*b+2*a*b*x2==1
        assert a*l*x2+b*l==0
        overlap=c*(a+b*x2)-d*b*v*x0
        assert overlap==(c-d*b*v)/a
        assert (1-overlap**2)*a*a-(b+c*d*v)**2==d*d*(1-(b*b+c*c)*v*v)
    print("1000 pure witnesses: normalization, overlap, exact squared remainder")


if __name__=="__main__":
    polar()
    witness()
