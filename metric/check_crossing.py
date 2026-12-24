"""Hopf-FLRW exact symbol and independent evolution checks. Python 3.9+."""
from fractions import Fraction as F
from itertools import product
from math import cos, exp, log, pi, sin
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_winding import T,N,W,H,curv,dot,lin
from check_characteristics import eliminate
if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def symbols():
    # Build all 36 directions and the full curvature contractions.
    # sigma=gamma=1, unit spatial covector, omega is the temporal frequency.
    basis = T+N+W+H
    blocks = [0]*4+[1]*4+[2]*4+[3]*24
    L = [[curv(t,x) for t in basis] for x in T]
    inner = [[F(dot(t,v)) for v in basis] for t in basis]
    def gram(a,b):
        return [[F(dot(x,y)) for y in b] for x in a]
    tt,xx,yy,zz = [gram(a,a) for a in L]
    tx = gram(L[0],L[1])
    def P(u,w,x):
        def entry(i,j):
            return ((1-x*x)*(inner[i][j]-u*u*tt[i][j]
                  +w*w*(xx[i][j]+yy[i][j]+zz[i][j]))
                  -u*u*x*x*tt[i][j]-w*w*xx[i][j]-u*w*x*(tx[i][j]+tx[j][i]))
        return [[entry(i,j) for j in range(36)] for i in range(36)]
    for u,w in [(F(1,3),F(2,3)),(F(1),F(1,3)),(F(5,4),F(0))]:
        for x in (-2,-1,0,1,2):
            mat = P(u,w,x)
            assert all(mat[i][j]==0 for i,j in product(range(36),repeat=2)
                       if blocks[i]!=blocks[j])
            for b in [0,4]:
                m = mat[b:b+4]
                det2 = m[0][b]*m[1][b+1]-m[0][b+1]*m[1][b]
                if b:
                    ref = (1-x*x)*(1-u*u-(1+w*w)*x*x)
                    other = (1+w*w)*(1-x*x)
                else:
                    ref = (1+2*w*w)*(1-x*x)*(1+2*w*w-u*u-(1+3*w*w)*x*x)
                    other = 1+w*w-u*u-(1+2*w*w)*x*x
                assert det2==ref
                for j in (2,3):
                    assert m[j][b+j]==other
                    assert all(m[j][b+k]==0 for k in range(4) if k!=j)
            for i,j in product(range(8,36),repeat=2):
                speed_factor = ((4+2*w*w-u*u-(4+3*w*w)*x*x)/4 if i<12 else 1-x*x)
                assert mat[i][j]==inner[i][j]*speed_factor
    assert eliminate(P(F(1),F(1,3),0))==35
    assert eliminate(P(F(1,3),F(2,3),1))==8
    print('Full 36-direction symbol: block polynomials, 28 light modes and the double zero pass')


def integrate(delta,L,step):
    # Independent variable y=delta chi. State is p, z and log(a/A).
    def data(y,state):
        p,z,b = state
        s = sin(y/delta)
        g = delta**2*exp(-L-2*b)
        h = g*p*p/delta**2
        return s,g,h
    def rhs(y,state):
        p,z,b = state
        s,g,h = data(y,state)
        c = cos(y/delta)
        return ((2*z-3*delta*s*c*(1+2*g*s*s+h)/p)/(1+3*g*s*s),
                (2+3*g*s*s)*p+3*g*delta**2*s**4/p,-z/p)
    def advance(y,state,dy):
        def shift(k,f):
            return tuple(v+dy*f*w for v,w in zip(state,k))
        k1 = rhs(y,state)
        k2 = rhs(y+dy/2,shift(k1,.5))
        k3 = rhs(y+dy/2,shift(k2,.5))
        k4 = rhs(y+dy,shift(k3,1))
        return shift([a+2*b+2*c+d for a,b,c,d in zip(k1,k2,k3,k4)],1/6)
    state = (1.,0.,0.)
    for i in range(int((L+10)/step)):
        y = i*step
        p,z,b = state
        s,g,h = data(y,state)
        rhs_constraint = (1+3*g*s*s)*p*p+3*delta**2*s*s*(1+g*s*s)
        assert abs(rhs_constraint/(1+z*z)-1)<1e-7
        assert p>0 and z>=0
        next_state = advance(y,state,step)
        if data(y+step,next_state)[2]>=1:
            lo,hi = 0.,step
            for _ in range(40):
                mid = (lo+hi)/2
                if data(y+mid,advance(y,state,mid))[2]<1:
                    lo = mid
                else:
                    hi = mid
            end = advance(y,state,hi)
            return y+hi, end[2]+L/6
        state = next_state
    raise AssertionError('Did not reach the observer threshold')


def crossing():
    delta = .2
    values = []
    for L in (14,26,38,50):
        a,b = integrate(delta,L,.002)
        y,r = integrate(delta,L,.001)
        assert max(abs(a-y),abs(b-r))<1e-7
        count = int(y/(pi*delta))
        charge = (1-(-1)**count)//2
        assert y>pi*delta
        print('log(1/h0)=%2d  y*=%.6f  complete passages=%d  signed sum=%d' %
              (L,y,count,charge))
        values.append((y-L/6,r))
    assert max(abs(v-w) for v,w in zip(values[-1],values[-2]))<1e-7
    print('Constraint, step refinement, logarithmic passage law and scale exponent pass')


if __name__=='__main__':
    symbols()
    crossing()
    print('PASS')
