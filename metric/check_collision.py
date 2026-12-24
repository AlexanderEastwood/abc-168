"""Two spatial curvature readings. Exact algebra and limiting wave quadrature."""
from fractions import Fraction as F
from itertools import permutations,product
from math import pi,tanh,cos,sin,sqrt
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_characteristics import eliminate,transpose
from check_beam import mul

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

indices = range(3)
def mat(f):
    return [[f(i,j) for j in indices] for i in indices]


def diff(a,b):
    return mat(lambda i,j:a[i][j]-b[i][j])


def sym(a):
    return mat(lambda i,j:a[i][j]+a[j][i])


def signal(C,D,E):
    return sym(mul(transpose(D),C,E))


def entries(a):
    return [a[i][j] for i,j in product(indices,repeat=2) if i<=j]


def exact():
    M = mat(lambda i,j:(-3,1,1)[i]*int(i==j))
    d = mat(lambda i,j:(-2,2,3)[i]*int(i==j))
    J = mat(lambda i,j:int(i+j==1))
    v = F(1,7)
    D = mat(lambda i,j:d[i][j]+v*J[i][j])
    E = mat(lambda i,j:d[i][j]-v*J[i][j])
    cols = []
    for i,j in product(indices,repeat=2):
        C = mat(lambda a,b:int((i,j)==(a,b)))
        cols.append(entries(signal(C,M,M))+entries(signal(C,D,E)))
    assert eliminate([c[:6] for c in cols])==6 and eliminate(cols)==9
    for p,q,r in [(1,2,3),(-2,1,7)]:
        K = [[0,p,q],[-p,0,r],[-q,-r,0]]
        a = signal(K,D,E)
        assert (a[0][0],a[0][2],a[1][2])==tuple(2*v*x for x in (4*p,3*r,3*q))
    print('Rational tests: midpoint rank 6, two-sample rank 9, skew coefficients verified')
    codes = set()
    for perm in permutations(indices):
        orient = (-1)**sum(perm[i]>perm[j] for i in indices for j in range(i+1,3))
        for signs in product((-1,1),repeat=3):
            C = mat(lambda i,j:signs[i]*int(j==perm[i]))
            parity = orient*signs[0]*signs[1]*signs[2]
            N = diff(mat(lambda i,j:2*int(i==j)),sym(C))
            tr = sum(C[i][i] for i in indices)
            other = 2-tr+parity
            assert 0<=other<=4
            spectrum = sorted([2-2*parity,other,other])
            assert spectrum[0]-spectrum[1]+spectrum[2]==2-2*parity
            def poly(t):
                B = diff(mat(lambda i,j:t*int(i==j)),N)
                return sum(B[0][i]*(B[1][(i+1)%3]*B[2][(i+2)%3]
                         -B[1][(i+2)%3]*B[2][(i+1)%3]) for i in indices)
            assert all(poly(t)==(t-other)**2*(t-2+2*parity) for t in range(6))
            codes.add(tuple(entries(signal(C,M,M))+entries(signal(C,D,E))))
    assert len(codes)==48
    print('All 48 signed permutations separated, parity statistic verified')


def derivatives(d,s,panels):
    # Average over mu=cos(angle to the longitudinal axis). Width radius 1.
    # W=1, psi(r)=pi*(1-tanh(r/(1-r*r))) in the ball.
    axial = transverse = 0.
    for k in range(panels+1):
        t = 2*k/panels-1
        r = sqrt(d*d+s*s-2*d*s*t)
        if r>=1:
            continue
        f = tanh(r/(1-r*r))
        p = pi*(1-f)
        dp = -pi*(1-f*f)*(1+r*r)/(1-r*r)**2
        H = sin(p)/r
        h = (dp*cos(p)-H)/r**2
        weight = 1 if k in (0,panels) else (4 if k%2 else 2)
        axial += weight*(H+h*(d-s*t)**2)
        transverse += weight*(H+h*s*s*(1-t*t)/2)
    return axial*s/(3*panels), transverse*s/(3*panels)


def wave():
    d,s,u = 1.5,.85,.075
    for offset in (0.,u):
        dist = sqrt(d*d+offset*offset)
        a,b = derivatives(dist,s,16384)
        aa,bb = derivatives(dist,s,8192)
        assert abs(aa-a)+abs(bb-b)<1e-10
        assert a<0<b
        v = -(a-b)*d*offset/dist**2
        if offset:
            assert v>0 and b+(a-b)*d*d/dist**2<0
        print('Scaled transverse offset %.3f: a=%.7f b=%.7f cross=%.7f' % (offset,a,b,v))
    assert derivatives(d,.49,4096)==(0.,0.)


if __name__=='__main__':
    exact()
    wave()
    print('PASS')
