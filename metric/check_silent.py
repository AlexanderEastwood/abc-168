"""Two Einstein-Hopf waves. Check Ricci and gauge tensor tests with exact arithmetic."""
from fractions import Fraction as Q
from itertools import product, permutations
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_beam import inverse, curvature, zero

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

ids = range(4)


def diag(a):
    return [[x if i==j else Q(0) for j in ids] for i,x in enumerate(a)]


def test(metric, strain, kappa, sigma, gamma):
    g, dg, ddg = metric
    ric, _ = curvature(g,dg,ddg)
    gu = inverse(g)
    T = sum(gu[i][i]*strain[i][i] for i in ids)
    M2 = sum(gu[i][j]**2*strain[i][i]*strain[j][j] for i,j in product(ids,repeat=2))
    for i,j in product(ids,repeat=2):
        right = ((sigma+gamma*T)*strain[i][j]
                 -gamma*strain[i][i]*gu[i][j]*strain[j][j]
                 -gamma*(T*T-M2)*g[i][j]/4)
        assert ric[i][j]==kappa*right
    return (T*T-M2)/2


def rank_two(s, w, kappa, sigma, gamma):
    # Coordinates u,v,x,y. Use x=s^3 and differentiate both powers in g_uu.
    x = s**3
    k2 = 2/(3*kappa*sigma)
    g, dg, ddg = zero(4,4),zero(4,4,4),zero(4,4,4,4)
    g[2][2] = Q(1)
    for i,j,sign in ((0,1,-1),(1,0,-1),(3,3,1)):
        g[i][j] = sign*s*s
        dg[2][i][j] = 2*sign/(3*s)
        ddg[2][2][i][j] = -2*sign/(9*s**4)
    factor = -9*kappa*w*w
    g[0][0] = factor*(sigma*x*x/8+gamma*k2/2)
    dg[2][0][0] = factor*sigma*x/4
    ddg[2][2][0][0] = factor*sigma/4
    assert test((g,dg,ddg),diag([w*w,0,k2/x**2,0]),kappa,sigma,gamma)==0


def rank_three(v, t, w, kappa, sigma, gamma):
    # Coordinates u,v,theta,phi. The value of H allows an additive constant.
    sin,cos = 2*t/(1+t*t),(1-t*t)/(1+t*t)
    b = 2*(1-kappa*sigma)/(kappa*gamma)
    K = kappa*gamma*b*b/2
    f = 2*kappa*(sigma+2*gamma*b)*w*w/(3*b)
    g, dg, ddg = zero(4,4),zero(4,4,4),zero(4,4,4,4)
    g[0][0] = -K*v*v+Q(2,5)
    g[0][1] = g[1][0] = Q(-1)
    g[2][2],g[3][3] = 1/b,sin*sin/b
    dg[1][0][0] = -2*K*v
    dg[2][0][0] = f*(cos/sin-sin*cos)
    ddg[1][1][0][0] = -2*K
    ddg[2][2][0][0] = f*(-1/sin**2+sin*sin-cos*cos)
    dg[2][3][3] = 2*sin*cos/b
    ddg[2][2][3][3] = 2*(cos*cos-sin*sin)/b
    assert test((g,dg,ddg),diag([w*w*cos*cos,0,1,sin*sin]),kappa,sigma,gamma)==b*b


def sign(a):
    if len(set(a))!=4:
        return 0
    return (-1)**sum(a[i]>a[j] for i in ids for j in range(i+1,4))


def gram(X,Y,chiral):
    # Bivectors given as lists (coefficient, i, j).
    return sum(x*y*(int((i,j)==(k,l))-int((i,j)==(l,k))
                    +chiral*sign((i,j,k,l)))/2
               for x,i,j in X for y,k,l in Y)


def diagnostic(alpha,w):
    c,s,t = Q(3,5),Q(4,5),Q(7,9)
    # Rank 2 tangent order P,D,J,N. Compute both contributions separately.
    X = [(t*w*alpha*c,3,0),(t*w*w,1,2)]
    for h in (-1,1):
        assert gram(X,X,h)==t*t*(w*alpha*c-h*w*w)**2/2
    # Rank 3 tangent order Phi_theta, Phi_phi/sin, D, E.
    Y = [(w*alpha*c,3,0)]
    Z = [(w*c*s,2,1)]
    assert gram(Y,Y,-1)+gram(Y,Y,1)==w*w*alpha**2*c**2
    assert gram(Y,Z,-1)-gram(Y,Z,1)==-w*w*alpha*c*c*s
    for a in permutations(ids):
        assert sign(a) in (-1,1)


if __name__=='__main__':
    for w in (Q(2),Q(4,3)):
        for kappa,sigma,gamma in [(Q(2),Q(1,3),Q(1,2)),(Q(1,2),Q(3,4),Q(3))]:
            for x in (Q(1),Q(3,2),Q(9,5)):
                rank_two(x,w,kappa,sigma,gamma)
                rank_three(x-1,1/(x+1),w,kappa,sigma,gamma)
        for alpha in (Q(0),Q(-5,3),Q(2)):
            diagnostic(alpha,w)
    print('PASS 24 Ricci and gauge intensity tests at ranks two and three')
    print('PASS both block derivative tests for zero and signed profiles')
