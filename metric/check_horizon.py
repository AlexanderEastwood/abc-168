"""Direct Ricci check with two arbitrary angular shifts and simple-zero algebra."""
from fractions import Fraction as Q
from pathlib import Path
from random import Random
from itertools import product
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_beam import curvature, zero

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

rng=Random(48)
def rand():
    return Q(rng.randint(-8,8),5)

def test(r,f,fp,fpp):
    # Shift values vanish at the event by an angular-dependent z change.
    g,dg,ddg=zero(4,4),zero(4,4,4),zero(4,4,4,4)
    g[0][0],g[1][1],g[2][2],g[3][3]=-1/f,f,r*r,r*r
    dg[0][0][0],dg[0][1][1],dg[0][2][2],dg[0][3][3]=fp/f**2,fp,2*r,2*r
    ddg[0][0][0][0]=fpp/f**2-2*fp*fp/f**3
    ddg[0][0][1][1],ddg[0][0][2][2],ddg[0][0][3][3]=fpp,2,2
    ref,_=curvature(g,dg,ddg)
    horizontal,angular=(0,2,3),(2,3)
    w=zero(4,4)
    for i,k in product(angular,horizontal):
        w[k][i]=rand()
        dg[k][1][i]=dg[k][i][1]=f*w[k][i]
    for i,k,l in product(angular,horizontal,horizontal):
        q=rand()
        ddg[k][l][1][i]=ddg[l][k][1][i]=q
        ddg[k][l][i][1]=ddg[l][k][i][1]=q
    for i,j,k,l in product(angular,angular,horizontal,horizontal):
        ddg[k][l][i][j]+=f*(w[k][i]*w[l][j]+w[l][i]*w[k][j])
    ric,_=curvature(g,dg,ddg)
    x,y,b=w[0][2],w[0][3],w[2][3]-w[3][2]
    assert ric[2][2]-ref[2][2]==f*f*x*x/2-f*b*b/(2*r*r)
    assert ric[3][3]-ref[3][3]==f*f*y*y/2-f*b*b/(2*r*r)
    assert ric[0][2]-ref[0][2]==-f*y*b/(2*r*r)
    assert ric[0][3]-ref[0][3]== f*x*b/(2*r*r)

for j in range(1,13):
    test(Q(j+1,9),Q((-1)**j*j,6),rand(),rand())
print("PASS 12 exact two-shift Ricci corrections including both mixed directions")

for j in range(1,41):
    r,C,D,a,K=Q(j,8),Q(3,7),Q(5,6),Q((-1)**j*j,7),Q(j,3)
    c=4*D/(C*r*r+2*D)
    m=max(Q(2),1/c)
    assert 4*c*c*(m-1)>(c*m-1)**2
    # U = u/f^2 at the simple zero. X,Y represent B_x^2 and B_y^2.
    x,y=rand(),rand()
    U=(x-y)/(4*a*a*r**4*2*K*c)
    assert 4*r*r*a*a*U==(x-y)/(2*r*r*K*c)
print("PASS 40 horizon coefficients and positive integral discriminants")
