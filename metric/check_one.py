"""Independent local tests of the lowest mixed coefficient and the two pure terms."""
from fractions import Fraction as Q
from itertools import product
from random import Random

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

D = range(4)
def full_ricci(inv, d, dd, indices):
    def low(i,j,k):
        return (d[j][k][i]+d[k][i][j]-d[i][j][k])/2
    G = [[[sum(inv[i][s]*low(s,j,k) for s in D) for k in D] for j in D] for i in D]
    def curvature(i,j,k,l):
        return ((dd[j][k][i][l]+dd[i][l][j][k]-dd[i][k][j][l]-dd[j][l][i][k])/2
              +sum(low(s,i,l)*G[s][j][k]-low(s,i,k)*G[s][j][l] for s in D))
    return [sum(inv[i][k]*curvature(i,j,k,l) for i,k in product(D,repeat=2)
                if inv[i][k]) for j,l in indices]

def zero():
    return [[Q(0) for _ in D] for _ in D]

def evaluate(u,j,phi,f,fx,lap,g,gx,w,wx):
    # On v=x=y=0. Before restriction U=u^j*(f+fx*x+lap*x^2/2),
    # W=v*(g+gx*x)+u^2*(w+wx*x), T=-U*W/2, A=1-phi*u*v.
    # Inverse exact when W=0. Otherwise only the first variation in u matters.
    U,W = u**j*f,u*u*w
    dU,dW = [j*u**(j-1)*f,Q(0),u**j*fx,Q(0)], [2*u*w,g,u*u*wx,Q(0)]
    hu,hv=zero(),zero()
    hu[0][0]=j*(j-1)*u**(j-2)*f if j>1 else Q(0)
    hu[0][2]=hu[2][0]=j*u**(j-1)*fx
    hu[2][2]=u**j*lap
    hv[0][0]=2*w
    hv[0][2]=hv[2][0]=2*u*wx
    hv[1][2]=hv[2][1]=gx
    inv=zero()
    inv[0][0],inv[1][1]=-W,-U
    inv[0][1]=inv[1][0]=Q(-1)
    inv[2][2]=inv[3][3]=Q(1)
    d=[zero() for i in D]
    dd=[[zero() for i in D] for k in D]
    for a in D:
        d[a][0][0]=dU[a]
        d[a][1][1]=dW[a]
        d[a][0][1]=d[a][1][0]=-(dU[a]*W+U*dW[a])/2
        for b in D:
            dd[a][b][0][0]=hu[a][b]
            dd[a][b][1][1]=hv[a][b]
            dd[a][b][0][1]=dd[a][b][1][0]=-(hu[a][b]*W+dU[a]*dW[b]+dU[b]*dW[a]+U*hv[a][b])/2
    for i in (2,3):
        d[1][i][i]=-2*phi*u
        dd[0][1][i][i]=dd[1][0][i][i]=-2*phi
        dd[1][1][i][i]=2*phi**2*u*u
    return full_ricci(inv,d,dd,[(0,0),(1,2),(2,2)])

rng=Random(12691)
def draw():
    return Q(rng.randint(-9,9),rng.randint(1,6))

for j in range(1,13):
    for _ in range(4):
        phi,f,fx,lap=[draw() for _ in range(4)]
        u=1+abs(draw())
        zero4=[Q(0)]*4
        ru,mix,ra=evaluate(u,j,phi,f,fx,lap,*zero4)
        assert mix == 0
        assert ru+2*phi*u**j*f == u**j*((j+2)*phi*f-lap/2)
        assert ra+2*phi == u**(j+2)*f*phi**2
print("PASS 48 pure curvature and area coefficients for orders 1 through 12")

# Only the linear coefficient in u is needed in the mixed case.
# At j=1, d has degree at most three, inverse at most two.
# Thus contraction by two inverse factors and two d factors has degree <=10.
for _ in range(20):
    f,fx,g,gx,w,wx=[draw() for _ in range(6)]
    nodes=list(range(-5,6))
    total=Q(0)
    for n in nodes:
        if n==0:
            continue
        wt=Q(1,n)
        for m in nodes:
            if m!=0 and m!=n:
                wt*=Q(-m,n-m)
        total+=wt*evaluate(Q(n),1,Q(0),f,fx,Q(0),g,gx,w,wx)[1]
    assert total == -wx-f*gx/4, (total,-wx-f*gx/4)
print("PASS 20 exact lowest mixed coefficients, including the quadratic trace term")
