"""Exact rational checks of the inverse and compact-slice examples."""
from fractions import Fraction as F
from math import prod, isqrt

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def rows(*values):
    return tuple(map(F,values))


def strain(m):
    t = sum(m)
    g = t*t-sum(x*x for x in m)
    s = tuple((1+t-x)*x-g/4 for x in m)
    assert sum(s)==t
    energy = t-2*s[0]
    a,b,c,d = -m[0],*m[1:]
    assert energy==a+b+c+d+a*(b+c+d)+b*c+b*d+c*d
    return s,energy,g/2,-prod(m)


def pair(p,B,u):
    r = 2+p
    a = (1-p)*r*(1+2*B)/2-B
    d = B+p*(p+3)*(1+2*B)/2
    base = (-a,B,B,d)
    V = (p,1,1,-r)
    t = sum(base)
    D = [1+t-2*m for m in base]
    assert sum(V)==0 and len(set(x*v for x,v in zip(D,V)))==1
    assert sum(1/x for x in D)==0 and D[3]<0
    plus,minus = [tuple(x+s*u*v for x,v in zip(base,V)) for s in (1,-1)]
    A,C = map(strain,(plus,minus))
    assert A[:2]==C[:2] and A[2]-C[2]==4*u*D[1]
    assert plus[1]+plus[3]/r==minus[1]+minus[3]/r
    return plus,minus,A,C


def thresholds():
    # A null gradient gives a length-two Jordan block M, with S=M.
    M = ((-F(1,4),-F(1,4)),(F(1,4),F(1,4)))
    for i in range(2):
        for j in range(2):
            sq = sum(M[i][k]*M[k][j] for k in range(2))
            assert sq==0
            # (I/2-M)^2 = I/4-S
            assert sum((F(i==k,2)-M[i][k])*(F(k==j,2)-M[k][j])
                       for k in range(2))==F(i==j,4)-M[i][j]
    print('Null Jordan block recovered')
    for n in (10,100,1000,10000):
        h = F(1,n)
        plus,minus,A,C = pair(h,h*h,h*h/2)
        for m in (plus,minus):
            assert -1<m[0]<0<m[1]==m[2]<m[3]
        assert 1<A[1]<1+4*h
        p = 1-h
        b = h*(p+2)/(p*p+2*p-1)
        plus,minus,E,G = pair(p,b/2,b/2)
        assert plus==(0,b,b,1+p) and minus==(-p*b,0,0,(p+3)/(p*p+2*p-1))
        assert E[3]==G[3]==0 and 2<E[1]<2+12*h
        for m in (plus,minus):
            assert prod(m)==0 and slopes(m,0,0,0)==(0,0)
        B = b/2+h**4
        a = (1-p)*(p+2)*(1+2*B)/2-B
        assert b/4<a/p<B
        _,_,L,T = pair(p,B,b/4)
        _,_,R,U = pair(p,B,a/p)
        assert L[3]>T[3]>0 and R[3]==0<U[3]
    print('Two threshold families verified through parameter 1/10000')


def equal_volume():
    # Symmetric averages and odd coefficients of polynomials of degree <=4.
    p,B = F(9,10),F(1,10)
    z = F(13311,2097500)
    a,d = F(37,500),F(1103,500)
    assert 0<z<(a/p)**2<B**2 and d-(2+p)*B>0 and a+p*B<1
    assert B+d/(2+p)==F(624,725) and F(725,624)/(2+p)==F(125,312)
    data = {}
    for u in map(F,range(5)):
        m,n,A,C = pair(p,B,u)
        assert m==(-a+p*u,B+u,B+u,d-(2+p)*u)
        assert A[3]-C[3]==u*(13311-2097500*u*u)/625000
        data[u] = (A[1],(A[3]+C[3])/2)
    # Interpolate in u^2 at 0,1,4.
    def even(i):
        return sum(data[j][i]*prod((z-k*k)/(j*j-k*k) for k in range(3) if k!=j)
                   for j in range(3))
    assert even(0)==F(16171321,5243750) and even(1)==F(40381616,274969140625)
    print('Equal signed densities feasible at full rank. Gauge intensity separates.')


def slopes(m,x,y,c):
    a,b,d = -m[0],m[1],m[3]
    U,V = (a+b)*(1+b+d),(a+d)*(1+2*b)
    db,dd = c-2*x*b,-F(5,2)*c-2*y*d
    da = (-4*x*U-2*y*V-2*(1+a+b+d)*db-(1+a+2*b)*dd)/(1+2*b+d)
    return ((da+db)*(1+b+d)+(a+b)*(db+dd),
            (da+dd)*(1+2*b)+2*(a+d)*db)


def compact():
    m,n,A,C = pair(F(1,2),F(7,10),F(1,5))
    assert m==tuple(F(x,10) for x in (-7,9,9,23))
    assert n==tuple(F(x,10) for x in (-9,5,5,33))
    assert A[0]==tuple(F(x,100) for x in (-461,211,211,379))
    assert A[1]==F(631,50) and A[3]==F(13041,10000) and C[3]==F(297,400)
    for M,j,s in [(m,45,1449),(n,25,1485)]:
        assert M[1]*F(50,91)==F(j,91) and M[3]*F(20,91)==F(91-j,91)
        assert -4*M[0]*M[1]*M[3]*F(2,5)==F(s,625)
    def col(x,y):
        return tuple(a-b for a,b in zip(slopes(m,x,y,0),slopes(n,x,y,0)))
    a,c = col(1,0)
    b,d = col(0,1)
    assert (a,b,c,d)==(F(48884,22525),-F(18374,22525),-F(36748,22525),-F(64016,67575))
    T = a*d-b*c
    assert T
    P,Q = slopes(m,0,0,1),slopes(n,0,0,1)
    assert P==(F(159,170),-F(134,85)) and Q==(-F(561,530),F(486,265))
    # Bound affine x,y at four corners of the rational root enclosure.
    N = 10**18
    def bounds(j):
        t = isqrt(j*N*N)
        return (F(t,25*N),F(t+1,25*N))
    for u in bounds(1449):
        for v in bounds(1485):
            l,r = (v*t-u*s for s,t in zip(P,Q))
            x,y = (d*l-b*r)/T,(a*r-c*l)/T
            assert slopes(m,x,y,u)==slopes(n,x,y,v)
            assert F('-2.11378567177')<x<F('-2.11378567175')
            assert F('-1.87769734232')<y<F('-1.87769734230')
    for x in map(F,('-2.11378567177','-2.11378567175')):
        for y in map(F,('-1.87769734232','-1.87769734230')):
            assert F('2.2545466469')<(F(91,50)+x*x+2*x*y)*2/A[1]<F('2.2545466470')
    print('Compact slice: equal Ricci, unequal absolute densities, matched first slopes at positive coupling')


if __name__=='__main__':
    thresholds()
    equal_volume()
    compact()
    print('PASS')
