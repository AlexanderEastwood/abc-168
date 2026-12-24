"""Local identities and numerical quadrature for the ADM tail bound."""
from fractions import Fraction as Q
from itertools import product
from math import cosh, sinh, sqrt, tanh

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def flux():
    # b = a(r) nn + c(r) (I-nn) at a rational direction.
    n = [Q(2,3), Q(2,3), Q(-1,3)]
    assert sum(x*x for x in n) == 1
    for r,a,c,da,dc in [(5,3,-4,1,-2),(9,1,1,3,0),(20,4,2,0,1)]:
        def db(k,i,j):
            ni = (int(i==k)-n[i]*n[k])/r
            nj = (int(j==k)-n[j]*n[k])/r
            return (dc*int(i==j)+(da-dc)*n[i]*n[j])*n[k]+(a-c)*(ni*n[j]+n[i]*nj)
        value = r*r*sum(n[i]*(db(j,i,j)-db(i,j,j)) for i,j in product(range(3),repeat=2))
        assert value == 2*r*a-2*r*(c+r*dc)
    for m in (1,3,7):
        for r in (1000,10000,100000):
            a = Q(2*m,r-2*m)
            assert Q(r,2)*a == m+Q(2*m*m,r-2*m)
            assert Q(r*r)*a*a/(4*m*m) == (1-Q(2*m,r))**-2
    print("Cartesian flux reduction and areal Schwarzschild coefficient verified")


def annulus():
    for length in (.25,1,3,8):
        b = length/sqrt(2)
        n = 4096
        norm = area = 0.
        for i in range(n+1):
            v = b*(2*i/n-1)
            f = 1-cosh(v)/cosh(b)
            df = -sqrt(2)*sinh(v)/cosh(b)
            w = 1 if i in (0,n) else 2 if i%2 == 0 else 4
            area += w*f
            norm += w*(f*f+df*df/2)
        exact = length-sqrt(2)*tanh(b)
        assert min(exact,1) > 0
        for result in [area,norm]:
            assert abs(result*length/(3*n)-exact) < 1e-9
    print("Annulus integral and squared norm agree to 1e-9 for four widths")


def wave():
    # Arbitrary values of F, F', F'' at r-t and -r-t.
    for r in [Q(1,7),Q(1),Q(19)]:
        a,b,c,d,e,f = 3,8,7,13,6,-4
        ut = (c-f)/r                  # second time derivative
        ur = (b+e)/r-(a-d)/r**2
        urr = (c-f)/r-2*(b+e)/r**2+2*(a-d)/r**3
        assert ut == urr+2*ur/r
    print("Radial free wave identity holds for the sample jets")


def signs():
    k = 7
    a = [[(i*5-j*3)%11-5 for j in range(k)] for i in range(k)]
    total = 0
    for eps in product((-1,1),repeat=k):
        total += sum(eps[i]*eps[j]*a[i][j]*(1 if a[j][j] >= 0 else -1)
                     for i,j in product(range(k),repeat=2))
    assert total == 2**k*sum(abs(a[i][i]) for i in range(k))
    print("Signed bilinear average verified over all 128 sign choices")


if __name__ == '__main__':
    flux()
    annulus()
    wave()
    signs()
    print("PASS")
