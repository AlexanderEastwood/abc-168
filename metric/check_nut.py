"""Direct rational Ricci jets and the two branches at fixed volume rate."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_beam import curvature, zero, inverse

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

k, sig, gam = Q(4,3), Q(7,8), Q(9,5)
axes = range(4)


def check(n, v, lam, mu, x):
    p = v*v+n*n
    mass = (lam*(v**4/3+2*n*n*v*v-n**4)+k*sig*(v*v-n*n)-k*gam/2+mu*v)
    dm = lam*(4*v**3/3+4*n*n*v)+2*k*sig*v+mu
    ddm = lam*4*p+2*k*sig
    f = mass/p
    df = (dm-2*v*f)/p
    ddf = (ddm-2*f-4*v*df)/p
    S = lam*p+k*sig+k*gam/(2*p)
    assert v*df+(v*v-n*n)*f/p == S
    assert ddf/2+v*df/p+2*n*n*f/p**2 == lam-k*gam/(2*p*p)
    eta, delta = [1,0,0,2*n*x], [0,0,0,2*n]
    g, dg, ddg = zero(4,4), zero(4,4,4), zero(4,4,4,4)
    source = zero(4,4)
    for i,j in product(axes, repeat=2):
        angular = Q(i==j and i>=2)
        a = eta[i]*eta[j]
        b = eta[i]*delta[j]+delta[i]*eta[j]
        base = f*a-eta[i]*(j==1)-eta[j]*(i==1)
        g[i][j] = base+p*angular
        dg[1][i][j] = df*a+2*v*angular
        dg[2][i][j] = f*b-delta[i]*(j==1)-delta[j]*(i==1)
        ddg[1][1][i][j] = ddf*a+2*angular
        ddg[1][2][i][j] = ddg[2][1][i][j] = df*b
        ddg[2][2][i][j] = 2*f*delta[i]*delta[j]
        source[i][j] = (lam-k*gam/(2*p*p))*base+S*angular
    ric, _ = curvature(g,dg,ddg)
    assert ric == source
    gu = inverse(g)
    assert gu[2] == [0,0,1/p,0] and gu[3] == [-2*n*x/p,0,0,1/p]
    assert sum(gu[i][j]*ric[i][j] for i,j in product(axes,repeat=2)) == 4*lam+2*k*sig/p
    grad = gu[1][1]*(2*v)**2
    twist = (2*n/p)**2*g[0][0]
    measured = (p*p*twist-grad)/(4*p)
    assert measured == f
    if f:
        assert p*p*twist/(4*measured) == n*n
        assert (measured*p-mass+mu*v)/v == mu


cases = list(product((Q(0), Q(1,4), Q(2,3)), (Q(3,7), Q(4)),
                     (Q(-1,7), Q(0), Q(1,3)), (Q(-1), Q(2,3))))
for index, values in enumerate(cases):
    check(*values, Q(index-15,7))
print("PASS",len(cases),"direct Ricci, angular inverse and twist checks")

count = 0
for p,L,t in product((Q(2), Q(3,7), Q(11,10)), (Q(2,5), Q(5), Q(14,5)), (Q(i,6) for i in range(1,32))):
    S = k*sig+k*gam/(2*p)
    tsq = (p*S+L*L)/(3*L*L)
    def rates(u):
        horizontal = L*u/p
        central = (S-L*L*(u*u-1)/p)/(2*L*u)
        return 2*horizontal+central, horizontal-central
    T, D = rates(t)
    other, delta = rates(tsq/t)
    assert T == other and D == -delta
    assert (t*t == tsq) == (D==0)
    count += 1
print("PASS",count,"equal volume rates and opposite shear checks")
