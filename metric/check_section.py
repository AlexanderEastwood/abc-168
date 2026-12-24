"""Rational Lie algebra check and direct radial quadrature for section.md."""
from fractions import Fraction as F
from itertools import product
from math import sin,cos,sqrt,exp,isclose

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def koszul():
    # D, S, J, H before dividing by sqrt(2), all norm-squared 2.
    def mat(entries):
        return [[entries.get((i+1,j+1),0) for j in range(5)] for i in range(5)]
    basis = [mat(d) for d in [{(1,1):1,(3,3):-1},{(1,3):1,(3,1):1},
                              {(1,3):1,(3,1):-1},{(4,4):1,(5,5):-1}]]
    ids = range(4)
    def bracket(a,b):
        return [[sum(a[i][k]*b[k][j]-b[i][k]*a[k][j] for k in range(5))
                 for j in range(5)] for i in range(5)]
    def dot(a,b):
        return sum(x*y for row,col in zip(a,b) for x,y in zip(row,col))
    c = {}
    for i,j in product(ids,repeat=2):
        t = bracket(basis[i],basis[j])
        for k in ids:
            c[i,j,k] = F(dot(t,basis[k]),2)
        assert dot(t,t)==2*sum(c[i,j,k]**2 for k in ids)
    gamma = {(i,j,k):(c[i,j,k]-c[j,k,i]+c[k,i,j])/2
             for i,j,k in product(ids,repeat=3)}
    assert gamma[1,0,2]==-1 and gamma[1,2,0]==1
    def curv(i,j,k,l):
        # Four entries in the unit basis. Two products cost a factor 1/2.
        return sum(gamma[j,k,b]*gamma[i,b,l]-gamma[i,k,b]*gamma[j,b,l]
                   -c[i,j,b]*gamma[b,k,l] for b in ids)/2
    for i in (0,2,3):
        for j in ids:
            assert curv(i,1,1,j)==({0:F(-7,2),2:F(1,2),3:F(0)}[i] if i==j else 0)
    assert sum(c[0,1,k]**2 for k in ids)/2==2
    print('Exact brackets, Koszul rotation and sectional values -7/2, 1/2, 0 verified')


def curvature(phi):
    x = sqrt(2)*phi
    k = -1.5-2*cos(x)
    assert abs(k-(-3.5*cos(x/2)**2+.5*sin(x/2)**2))<1e-13
    return k, -1.5*phi-sqrt(2)*sin(x), -3*x*x/8-x*sin(x)+1-cos(x)


def run(amp,alpha,steps):
    def rhs(s,state,D):
        P,A,C,c,_,_ = state
        second = s>=3
        v = s-(3 if second else 1)
        z = v*(1-v)
        phi = amp*exp(4-1/z) if z>0 else 0.
        d = phi*(1-2*v)/z**2 if z>0 else 0.
        da = (P-A)/s
        a = alpha*s*d*d*P/2
        if not second:
            return [a,da,da*phi/2,0.,0.,0.]
        k,l0,l1 = curvature(phi)
        direct = k*d*(D-c+A*phi/2)/s
        parts = (l0*(D-c)+A*l1/2)/s**2+da*(phi*l0-l1)/(2*s)
        return [a,da,0.,da*phi/2,direct,parts]
    def integrate(D):
        y = [1.,1.,0.,0.,0.,0.]
        h = 1/steps
        for i in range(3*steps):
            s = 1+i*h
            def inc(k,f):
                return [a+h*f*b for a,b in zip(y,k)]
            k1 = rhs(s,y,D)
            k2 = rhs(s+h/2,inc(k1,.5),D)
            k3 = rhs(s+h/2,inc(k2,.5),D)
            k4 = rhs(s+h,inc(k3,1),D)
            y = inc([a+2*b+2*c+d for a,b,c,d in zip(k1,k2,k3,k4)],1/6)
        return y
    D = integrate(0.)[3]
    P,A,C,c,I,J = integrate(D)
    assert D==c and D>0 and C>0 and I<0
    assert isclose(I,J,rel_tol=1e-7)
    slope = -2*alpha*C*C*I/(16*(P*A)**1.5)
    assert slope>0
    return slope


if __name__=='__main__':
    koszul()
    alpha = .0001
    for amp in (.125,1,4,12):
        a = run(amp,alpha,512)
        b = run(amp,alpha,1024)
        assert isclose(a,b,rel_tol=1e-6)
    print('Direct integral and integrated form agree at four amplitudes including 12')
    ratio = run(.1,alpha,1024)/run(.05,alpha,1024)
    assert abs(ratio-256)<1
    print('Weak-pulse proper-time slope ratio agrees with order eight within 1 of 256')
    print('PASS')
