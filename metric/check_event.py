"""Six-number Hopf experiment. Rational linear algebra and limiting radial waves."""
from fractions import Fraction as F
from itertools import product
from math import pi, sin, tanh
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_collision import mat, entries, sym, diff, mul, transpose, eliminate, derivatives

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def det(M):
    return sum(M[0][i]*(M[1][(i+1)%3]*M[2][(i+2)%3]
                      - M[1][(i+2)%3]*M[2][(i+1)%3]) for i in range(3))


def diag(*d):
    return mat(lambda i,j:d[i]*int(i==j))


def exact():
    # Abstract calibration with perpendicular unit directions in the first two axes.
    a,b,h,g = -F(300,91),-F(312,125),F(3,2),F(2)
    R,L = diag(a,1,1),diag(1,b,1)
    c,d = (a*a-1)/h**2, (b*b-1)/g**2
    assert c>d>1 and 1/h**2>1/g**2
    p,q,eps = h/a,g/b,F(1,20)
    assert eps**2*(a*b)**2*(p**2+q**2)<1
    def flux(Y):
        return p*Y[0][2]+q*Y[2][1]

    def measure(X):
        Y = mul(R,X,L)
        return entries(diff(sym(Y),diag(*([2*eps*flux(Y)]*3))))
    cols = [measure(mat(lambda i,j:F((i,j)==(s,t)))) for s,t in product(range(3),repeat=2)]
    assert eliminate(cols)==6
    n = 0
    for x,y,z in product(range(-2,3), repeat=3):
        if not (x or y or z):
            continue
        K = [[0,-z,y],[z,0,-x],[-y,x,0]]
        t = eps*flux(K)
        Y = mat(lambda i,j:K[i][j]+t*int(i==j))
        X = mul(diag(1/a,1,1),Y,diag(1,1/b,1))
        assert not any(measure(X))
        r2 = x*x+y*y+z*z
        assert det(Y)==t*(r2+t*t)
        u = (x,y,z)
        assert mul(transpose(Y),Y)==mat(lambda i,j:(r2+t*t)*int(i==j)-u[i]*u[j])
        if not t:
            A = mul(transpose(X),X)
            tr = sum(A[i][i] for i in range(3))
            assert 2*sum(v*v for row in A for v in row)>tr*tr
        n += 1
    print('Exact calibration: rank 6, singular-value and kernel tests on',n,'directions')

    B = [[h,0],[a,0],[0,1]]
    D = [[0,g],[1,0],[0,b]]
    H = diff(mul(B,transpose(B)),mul(D,transpose(D)))
    assert H[0][0]<0 and det(H)<0
    assert det(H)==(a*a-1)*(1-b*b)*(1/d-1/c)
    for i,j in [(0,1),(0,2),(1,2)]:
        assert H[i][i]*H[j][j]<H[i][j]**2
    v,w = [-F(7,25),F(24,25)],[-F(12,13),F(5,13)]
    V,W = [-v[1],v[0]],[-w[1],w[0]]
    C = [[V[i]*W[j] for j in range(2)]+[v[i]] for i in range(2)]+[w+[0]]
    P = diag(1,1,-1)
    X = diff(C,mul(P,C,P))
    assert mul(C,transpose(C))==diag(1,1,1)
    ER = [[h,a,0,0],[0,0,1,0],[0,0,0,1]]
    EL = [[0,1,0,0],[g,0,b,0],[0,0,0,1]]
    Y = mul(transpose(ER),X,EL)
    assert [Y[i][j]+Y[j][i]!=0 for i,j in product(range(4),repeat=2)]==[
        {i,j}=={0,3} for i,j in product(range(4),repeat=2)]
    print('Exact reflection pair differs only in normal flux. Three indefinite restrictions verified.')


def radial(r,s,N):
    def Q(u):
        return sin(pi*(1-tanh(u/(1-u*u)))) if u<1 else 0.
    left = r-s
    step = (1-left)/N
    I = J = 0.
    for i in range(N+1):
        u = left+step*i
        t = Q(u)*step/3*(1 if i in (0,N) else 4 if i%2 else 2)
        I += t
        J += t*(r*r+u*u-s*s)
    edge = 2*r*left*Q(left)
    return tuple(x/(4*r*r) for x in (2*r*I-edge-2*J/r, J/r, edge-2*s*I))


def smooth():
    s = .85
    results = []
    for r in (1.55,1.65):
        a,b,h = radial(r,s,4096)
        aa,bb = derivatives(r,s,16384)
        assert abs(a-aa)+abs(b-bb)<1e-9 and a<0<b and h>0
        step = .00001
        hh = r*(radial(r,s+step,4096)[1]-radial(r,s-step,4096)[1])/(2*step)
        assert abs(h-hh)<1e-8
        c,l = (a*a-b*b)/(h*h), (b/h)**2
        print('r=%.2f c=%.7f l=%.7f' % (r,c,l))
        results.append((c,l))
    (c,l),(d,k) = results
    assert c>d>1 and l>k>0 and 1.55+1.65>2*1.5


if __name__=='__main__':
    exact()
    smooth()
    print('PASS')
