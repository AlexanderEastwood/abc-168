"""Exact small-energy samples and a sharp curvature-bound witness."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_geometry import hermitian, projected

if not __debug__:
    raise SystemExit("Use Python without -O.")


def moment(n):
    # Mean of u^n for u=(1+cos x)/2 over a circle.
    return Q(comb(2*n,n),4**n)


def energy(m):
    a = moment(2*m)
    s = 4*(moment(2*m+1)-moment(2*m+2))
    b = m*m*(moment(2*m-1)-a)
    n,k = 2*m+2,2*m+1
    d = n*n*moment(2*m+2)-2*n*k*moment(2*m+1)+k*k*a
    assert all(t>0 for t in (a,s,b,d))
    return a**3+d*a*a+2*s*a*b


def mult(p,q):
    z = {}
    for i,x in p.items():
        for j,y in q.items():
            z[i+j] = z.get(i+j,0)+x*y
    return z


def fourier_energy(m):
    # A real Laurent polynomial for u and the coefficients of
    # (exp(ix)-exp(-ix))/2 for i*sin(x). Squared norms use Parseval.
    f = {0:1}
    for _ in range(m):
        f = mult(f, {-1:Q(1,4), 0:Q(1,2), 1:Q(1,4)})
    w = mult(f, {-1:Q(-1,2), 1:Q(1,2)})
    return sum(f.get(i,0)**2*f[j]**2*f[k]**2
               + (i*i+j*j+k*k)*w.get(i,0)**2*f[j]**2*f[k]**2
               for i,j,k in product(w,f,f))


def phase_bound():
    # Diagonal tangent metric on traceless H: squared dual norms
    # of df/sinh(s) and dr, respectively. The two are orthogonal.
    u = [Q(2,3),Q(-2,3),0,0,0]
    v = [Q(int(i<2),6)-Q(1,15) for i in range(5)]
    assert sum(u)==sum(v)==sum(a*b for a,b in zip(u,v))==0
    assert 30*sum(x*x for x in u)*sum(x*x for x in v)==Q(8,9)
    print("Squared phase-area coefficient after removing sinh(s):",Q(8,9))


def main():
    B = hermitian(diag=(1,-1,0,0,0))
    C = hermitian(block=(1,0,0,0))
    y = projected(B,C)
    assert y == tuple([0]*4+[2]+[0]*7)
    norm2 = 2*y[4]**2
    density = sum(int(abs(x)**2) for m in (B,C) for row in m for x in row)//2
    assert norm2 == 2*density*density == 8
    print('Central squared curvature norm',norm2,'energy density',density)
    for m in range(1,5):
        assert energy(m)==fourier_energy(m)
    print('Independent Fourier checks for m = 1, 2, 3, 4')
    print('m    mean energy     m^(3/2) times mean')
    last = None
    for m in (1,4,16,64,256,1024):
        z = energy(m)
        if last is not None:
            assert 0<z<last
        print(f'{m:4d} {float(z):.10f}    {float(z)*m**1.5:.8f}')
        last = z
    phase_bound()
    print('PASS')


if __name__ == '__main__':
    main()
