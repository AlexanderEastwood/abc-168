"""Direct Ricci tests of the projected curvature identity, using rational jets."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_beam import curvature, zero

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

rng = Random(72)
all4, horiz, vert = range(4), (2,3), (0,1)
b = (-1,1)


def sample():
    return Q(rng.randint(-5,5),7)


def test(p):
    # g = p(dx^2+dy^2) + sum b_a (dt^a + A_i^a dx^i)^2.
    # At the event A=0. Select its derivatives so that the vertical
    # divergence of A_i is the ith derivative of log(C) to first order.
    s, t = Q(2,7), Q(11,13)
    dp=[0,0,sample(),sample()]
    ddp=zero(4,4)
    for i,j in product(horiz,repeat=2):
        ddp[i][j]=ddp[j][i]=sample()
    slope=-t/(p*(s*p+t))
    curve=t*(2*s*p+t)/(p*(s*p+t))**2
    l=[slope*u for u in dp]
    ll=[[slope*ddp[i][j]+curve*dp[i]*dp[j] for j in all4] for i in all4]
    da,dda=zero(4,2,4),zero(4,4,2,4)
    for i in horiz:
        for m,a in product(all4,vert):
            da[m][a][i]=sample()
        da[1][1][i]=l[i]-da[0][0][i]
        for j in horiz:
            dda[0][j][0][i]=dda[j][0][0][i]=ll[i][j]
    g,dg,ddg=zero(4,4),zero(4,4,4),zero(4,4,4,4)
    for a in vert:
        g[a][a]=b[a]
        for i,m in product(horiz,all4):
            dg[m][a][i]=dg[m][i][a]=b[a]*da[m][a][i]
            for n in all4:
                ddg[m][n][a][i]=ddg[m][n][i][a]=b[a]*dda[m][n][a][i]
    for i,j in product(horiz,repeat=2):
        g[i][j]=p*(i==j)
        for m,n in product(all4,repeat=2):
            dg[m][i][j]=dp[m]*(i==j)
            ddg[m][n][i][j]=ddp[m][n]*(i==j)+sum(
                b[a]*(da[m][a][i]*da[n][a][j]+da[n][a][i]*da[m][a][j]) for a in vert)
    ric,_=curvature(g,dg,ddg)
    E=zero(4,2,2)
    for i,a,c in product(horiz,vert,vert):
        E[i][a][c]=-(da[c][a][i]+b[a]*b[c]*da[a][c][i])/2+(a==c)*l[i]/2
    out=zero(4,4)
    for i,j in product(horiz,repeat=2):
        term=sum(E[i][a][c]*E[j][c][a] for a,c in product(vert,repeat=2))
        conn=(dp[i]*l[j]+dp[j]*l[i]-(i==j)*sum(x*y for x,y in zip(dp,l)))/(2*p)
        out[i][j]=ric[i][j]+term-ll[i][j]+l[i]*l[j]/2+conn
    assert out[2][2]==out[3][3] and out[2][3]==out[3][2]==0


for k in range(32):
    test(Q(3+k,8))
print("PASS 32 projected curvature identities including nonzero shifts in derivatives")
count = 0
for a,b,c,d in product(range(-4,5),repeat=4):
    if a*b==c*d and a*d+b*c==0:
        assert (a==c==0 or b==d==0)
        count += 1
print("PASS",count,"pairs of trace-free vertical operators with a shared null kernel")
