"""Rational Ricci-jet checks for an aligned null hypersurface family."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_beam import curvature, zero

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

rng = Random(1212)
r = range(4)
ang = (2,3)


def value():
    return Q(rng.randrange(-6,7), 9)


def metric():
    g,dg,ddg = zero(4,4),zero(4,4,4),zero(4,4,4,4)
    g[0][1]=g[1][0]=-1
    for j in (0,2,3):
        g[j][0]=g[0][j]=value()
        for i in r:
            dg[i][0][j]=dg[i][j][0]=value()
            for k in range(i+1):
                x = value()
                ddg[i][k][0][j]=ddg[i][k][j][0]=x
                ddg[k][i][0][j]=ddg[k][i][j][0]=x
    return g,dg,ddg


def angular(jets,R,dR,ddR):
    g,dg,ddg=jets
    for j in ang:
        g[j][j]=R*R
        for a in r:
            dg[a][j][j]=2*R*dR[a]
            for b in r:
                ddg[a][b][j][j]=2*(R*ddR[a][b]+dR[a]*dR[b])
    return curvature(g,dg,ddg)[0]


def general(R,stationary):
    g,dg,ddg=metric()
    dR=[value() for _ in r]
    ddR=zero(4,4)
    for a,b in product(r, repeat=2):
        ddR[a][b]=ddR[b][a]=value()
    if stationary:
        dR[1]=0
        for a in r:
            ddR[1][a]=ddR[a][1]=0
    ric=angular((g,dg,ddg),R,dR,ddR)
    assert ric[1][1]==-2*ddR[1][1]/R
    for i in ang:
        predicted=(-ddg[1][1][0][i]/2+g[0][i]*(ddR[1][1]/R+(dR[1]/R)**2)
                   -ddR[1][i]/R+dR[1]*dR[i]/R**2)
        assert ric[1][i]==predicted
    if stationary:
        trace=-sum(ddR[i][i]/R-(dR[i]/R)**2 for i in ang)
        for i,j in product(ang, repeat=2):
            grad=(dR[j]*dg[1][0][i]+dR[i]*dg[1][0][j]
                  -(i==j)*sum(dR[l]*dg[1][0][l] for l in ang))/R
            assert ric[i][j]==((i==j)*trace+grad
                               -(ddg[i][1][0][j]+ddg[j][1][0][i])/2
                               -dg[1][0][i]*dg[1][0][j]/2)


def expanding(R):
    g,dg,ddg=metric()
    for i in ang:
        g[i][0]=g[0][i]=0
        for j in r:
            dg[j][0][i]=dg[j][i][0]=0
            for k in r:
                ddg[j][k][0][i]=ddg[j][k][i][0]=0
    ric=angular((g,dg,ddg),R,[0,1,0,0],zero(4,4))
    assert ric[0][1]==-ddg[1][1][0][0]/2-dg[1][0][0]/R
    for i in ang:
        assert ric[i][i]==g[0][0]+R*dg[1][0][0]
        assert ric[0][i]==-ddg[1][i][0][0]/2
    assert ric[0][0]+g[0][0]*ric[0][1]==(
        -dg[0][0][0]/R-sum(ddg[i][i][0][0] for i in ang)/(2*R**2))


def wave(K):
    g,dg,ddg=metric()
    v=value()
    a,b=g[0][2:]
    dg[1][0][0]=-2*K*v
    ddg[1][1][0][0]=-2*K
    for i in ang:
        dg[1][0][i]=dg[1][i][0]=0
        for j in r:
            ddg[1][j][0][i]=ddg[1][j][i][0]=0
            ddg[j][1][0][i]=ddg[j][1][i][0]=0
    for j in (0,2,3):
        ddg[1][j][0][0]=ddg[j][1][0][0]=0
    ric=angular((g,dg,ddg),Q(1),[0]*4,zero(4,4))
    curl=dg[2][0][3]-dg[3][0][2]
    dc=[ddg[i][2][0][3]-ddg[i][3][0][2] for i in r]
    div=sum(dg[i][0][i] for i in ang)
    ddiv=sum(ddg[0][i][0][i] for i in ang)
    lap=sum(ddg[i][i][0][0] for i in ang)
    assert ric[0][1]==K
    assert ric[0][2]==dc[3]/2 and ric[0][3]==-dc[2]/2
    assert ric[0][0]+K*g[0][0]==K*(a*a+b*b)+K*v*div+ddiv+(curl**2-lap)/2


for j in range(16):
    R=Q(j+2,5)
    general(R,False)
    general(R,True)
    expanding(R)
    wave(R)
print("PASS 64 direct Ricci checks including arbitrary angular shifts")

for i in range(1,101):
    z=Q(i,101)
    sig,gam=Q(4,7), Q(1,3)
    r0=(z**-2-sig)/gam
    assert r0>0
    dr=-2/(gam*z**3)
    ddr=6/(gam*z**4)
    phi_w=-dr/(2*r0*r0)
    phi_ww=(-ddr/(2*r0**2)+dr**2/r0**3)/r0
    assert phi_w==gam*z/(1-sig*z*z)**2
    assert phi_ww==gam*(1+3*sig*z*z)/(1-sig*z*z)**3/r0
    assert sig*r0+gam*r0*r0/2==(z**-4-sig**2)/(2*gam)
print("PASS 100 conformal Hessian and pole identities")
