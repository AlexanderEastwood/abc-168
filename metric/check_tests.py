"""Exact checks at random orthogonal metric jets satisfying the angular flux."""
from fractions import Fraction as F
from itertools import product
from random import Random

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

rng = Random(95771)
D = range(4)
B = range(2)
E = range(2,4)

def val():
    return F(rng.randrange(-6,7),rng.randrange(1,6))

def pos():
    return 1+abs(val())

def zero():
    return [[F() for _ in D] for _ in D]

def ricci(q,d,dd):
    """Differentiate the Christoffel symbols, then contract."""
    def low(m,i,j):
        return (d[i][m][j]+d[j][m][i]-d[m][i][j])/2
    G = [[[sum(q[r][m]*low(m,i,j) for m in D)
           for j in D] for i in D] for r in D]
    def dg(s,r,i,j):
        return sum(q[r][m]*((dd[s][i][m][j]+dd[s][j][m][i]-dd[s][m][i][j])/2
                    -sum(d[s][m][t]*G[t][i][j] for t in D)) for m in D)
    def component(i,j):
        return sum(dg(r,r,i,j)-dg(j,r,i,r)
                   +sum(G[r][r][t]*G[t][i][j]-G[r][j][t]*G[t][i][r] for t in D)
                   for r in D)
    return G,component

def test():
    # At the jet choose k=(1,0), ell=(0,1) as in the null angle argument.
    a, sigma, gamma = pos(), pos(), pos()
    p, beta, H = a*a, rng.choice((-1,1))*pos(), val()
    c = gamma/(sigma*p+gamma)
    q = zero()
    q[0][0], q[0][1], q[1][0] = -H/beta**2, 1/beta, 1/beta
    q[2][2]=q[3][3]=1/p
    dw = [val() for _ in D]
    hw = zero()
    d = [zero() for _ in D]
    dd = [[zero() for _ in D] for _ in D]
    for i in D:
        for j in E:
            d[i][j][j] = 2*p*dw[i]
        for m,n in [(0,0),(0,1),(1,1)]:
            d[i][m][n]=d[i][n][m]=val()
        if i in E:
            d[i][0][1]=d[i][1][0]=beta*(2*c*dw[i]-q[0][0]*d[i][0][0]/2)

    P = {i:[[sum(q[m][r]*d[i][r][n] for r in B)/2 for n in B]
            for m in B] for i in E}
    def tr(i,j):
        return sum(P[i][m][n]*P[j][n][m] for m,n in product(B,repeat=2))
    def gram(i,j):
        return tr(i,j)-2*c*c*dw[i]*dw[j]

    for i,j in product(D,repeat=2):
        if i>j:
            continue
        hw[i][j]=hw[j][i]=val()
        z = dd[i][j]
        for l in E:
            z[l][l] = 2*p*(hw[i][j]+2*dw[i]*dw[j])
        for m,n in [(0,0),(0,1),(1,1)]:
            z[m][n]=z[n][m]=val()
        if i in E and j in E:
            # d_j tr P_i = tr(b^{-1} b_ij)/2 - 2 tr(P_i P_j)
            target = 2*c*hw[i][j]-4*c*(1-c)*dw[i]*dw[j]+2*tr(i,j)
            z[0][1]=z[1][0]=beta*(target-q[0][0]*z[0][0]/2)
        dd[j][i] = z

    G,R = ricci(q,d,dd)
    halfbox = sum(q[i][j]*p*(hw[i][j]+2*dw[i]*dw[j]-sum(
        G[l][i][j]*dw[l] for l in B)) for i,j in product(B,repeat=2))
    lap = sum(hw[i][i] for i in E)
    dw2 = sum(dw[i]**2 for i in E)
    for i,j in [(2,2),(2,3),(3,3)]:
        rhs = -2*c*hw[i][j]-2*(3*c*c-4*c)*dw[i]*dw[j]-gram(i,j)
        if i==j:
            rhs -= lap+halfbox+2*c*dw2
        assert R(i,j)==rhs
    assert gram(2,2)*gram(3,3)-gram(2,3)**2<=0
    # The angular derivative of the first base null line gives a direction
    # with zero Gram length using e perpendicular to grad theta.
    theta = {i:-d[i][0][0]/(2*beta) for i in E}
    e = {2:theta[3],3:-theta[2]}
    assert sum(gram(i,j)*e[i]*e[j] for i,j in product(E,repeat=2))==0
    # Two derivatives of b(k,k)=0. The -k in d^2 k/d theta^2 is null.
    lhs = F()
    for i in E:
        t = theta[i]
        t2 = -(dd[i][i][0][0]+4*t*d[i][0][1]+2*H*t*t)/(2*beta)
        lhs += t2+(2*c*dw[i]-H*t/beta)*t
    hess = a*(hw[0][0]+dw[0]**2-sum(G[l][0][0]*dw[l] for l in B))
    assert R(0,0)==beta*lhs/p-2*hess/a

for _ in range(64):
    test()
print("PASS 64 angular Ricci and null acceleration identities")
print("PASS 64 Lorentz Gram determinants and null projections")
