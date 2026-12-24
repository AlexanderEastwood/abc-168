"""Exact normalization, rational identities and polynomial degeneracy tests."""
from fractions import Fraction as Q
from itertools import product
from math import isclose

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

def poly(t,b,L,J,K,lam):
    return (lam/3*t**3+(1+lam*b+J)*t*t
            -(4*lam*b*b+3*b+K/2+(b+L)*J)*t
            +8*lam*b**3/3+2*b*b+K*b/2+L*(b+L)*J-L*L*(b+L)*J/(t+L))

count = 0
for C0,n,x,m,L,J,K,lam in product((Q(2,3),Q(4)),(Q(0),Q(3,5)),
        (Q(1,2),Q(2),Q(4)),(Q(-2),Q(0),Q(1)),(Q(0),Q(7,3)),
        (Q(0),Q(8,3)),(Q(2),Q(1,3)),(Q(-1),Q(0),Q(1,8))):
    C, v, N = C0*C0, C0*x, C0*n
    mass = m*C0**3
    p = v*v+N*N
    t, b = p/C, N*N/C
    F = (lam*(v**4/3+2*N*N*v*v-N**4)+C*(v*v-N*N)-C*C*K/2+mass*v)/p
    vdot2 = F*(1+L/t)+C*J
    G = t*t*v*v*vdot2/(C*C*(t+L))
    P = lam*(t*t+4*b*t-8*b*b)/3+t-2*b-K/2
    assert G == (t-b)*P+m*x**3+J*t*t*(t-b)/(t+L)
    assert (2/t-1/(t+L)-1/(2*(t-b)))*2*t*(t+L)*(t-b) == t*t+(3*L-2*b)*t-4*L*b
    assert G == poly(t,b,L,J,K,lam)+m*x**3
    low, high = lam-K/(2*t*t), lam+1/t+K/(2*t*t)
    scalar, square = 2*(low+high), 2*(low*low+high*high)
    assert square-(scalar/2)**2 == (high-low)**2
    assert (scalar-4*lam)*t == 2
    assert low == lam-K*(scalar-4*lam)**2/8
    rictt = -low*(1+L/t)+high*L/t
    assert (rictt+low)*t/(high-low) == L
    count += 1
print("PASS", count, "scalar, geodesic and coefficient identities")

tested = 0
for i,j in product(range(26),repeat=2):
    if i>=j:
        continue
    a,b = Q(i,10),Q(j,10)
    K = Q(7,9)
    lam = -3/(4*(a+b))
    def const(n):
        return 8*lam*n**3/3+2*n*n+K*n/2
    assert (const(b)-const(a))/(b-a) == 2*a*b/(a+b)+K/2 > 0
    k = 8*(a*a+a*b+b*b)/3-2*(a+b)
    if k>0:
        assert b>Q(1,2) and b*b-b-k<0
        tested += 1
print("PASS", tested, "excluded massless coincidences with negative Lambda")

# Test the derivative quotient in section 3 from logarithmic derivatives.
for b1, b2, L in product((0., .3, 1.3), (.1,.9), (0.,3.,5.)):
    for t in (1.5,2.,3.,4.,9.):
        f = ((t-b2)/(t-b1))**1.5
        g = (t-b2)**1.5/(t+L)**4
        ratio = g*(1.5/(t-b2)-4/(t+L))/(1.5*f*(1/(t-b2)-1/(t-b1)))
        exact = (t-b1)**2.5/(t+L)**5*(-5*t+3*L+8*b2)/(3*(b2-b1))
        assert isclose(ratio,exact,rel_tol=1e-11,abs_tol=1e-14)
print("PASS 90 derivative quotient checks")
