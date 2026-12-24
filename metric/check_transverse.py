"""Check the orbit obstruction with rational differentiation and first variations."""
from fractions import Fraction as Q
from itertools import product
from random import Random

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

# Derivatives through order three in log(sqrt(p)), by truncated Taylor series.
class Jet:
    def __init__(self, *a):
        self.x = tuple(map(Q,a)) + (Q(0),)*(4-len(a))

    def __add__(self, y):
        if not isinstance(y,Jet):
            y = Jet(y)
        return Jet(*(a+b for a,b in zip(self.x,y.x)))

    __radd__ = __add__

    def __mul__(self, y):
        if not isinstance(y,Jet):
            y = Jet(y)
        return Jet(*(sum(self.x[i]*y.x[j-i] for i in range(j+1)) for j in range(4)))

    __rmul__ = __mul__

    def D(self):
        return Jet(*(i*self.x[i] for i in range(1,4)))

    def inv(self):
        z = [1/self.x[0]]
        for j in range(1,4):
            z.append(-z[0]*sum(self.x[i]*z[j-i] for i in range(1,j+1)))
        return Jet(*z)


for i in range(1,41):
    p0 = Q(i,9)
    p = p0*Jet(1,2,2,Q(4,3))
    c = (1+p).inv()
    b = 1+2*c
    d = -1*b + (-1)*b.D()*b.inv()
    T = Q(1,2)*(2+(-1)*b+(-1)*d)
    E = (1+(-2)*b+(-1)*d)*T+Q(-1,2)*T.D()
    lead = E.D()+3*(d+b)*E
    u = 1/(1+p0)
    assert lead.x[0] == 8*u*(u-1)*(2*u**4+8*u**3-18*u**2+19*u-2)/(2*u+1)**3
    if i == 9:
        assert lead.x[0] != 0

# After changing variables to y=sigma*p+gamma, the y^2 coefficient
# of the numerator (including dp/dy) determines the log term.
for La,si,ga,ka in product(map(Q,(-3,0,2)),(Q(1),Q(5,4)),(Q(1,3),Q(3)),(Q(1),Q(5))):
    y = Jet(0,1)
    p = (y+(-ga))*(1/si)
    numerator = (3*La*p*p+ka*si*p+(-ka*ga/2))*(y+2*ga)*(-1/si)
    assert numerator.x[2] == -ka/si
    p = Jet(2,4,4,Q(8,3))
    weight = p*p*p*(si*p+ga).inv()*(si*p+ga).inv()
    assert weight.D().x[0] == 2*(1+2*ga/(2*si+ga))*weight.x[0]
print("PASS 40 leading determinant coefficients and 24 logarithmic residues")

# The trace recurrences and determinant evolution need no diagonalization.
ID = [[Q(i==j) for j in range(3)] for i in range(3)]
def mul(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
def tr(A):
    return sum(A[i][i] for i in range(3))
def add(*terms):
    return [[sum(c*A[i][j] for c,A in terms) for j in range(3)] for i in range(3)]
def det(A):
    return sum(A[0][j]*(A[1][(j+1)%3]*A[2][(j+2)%3]-A[1][(j+2)%3]*A[2][(j+1)%3])
               for j in range(3))

rng = Random(177)
for _ in range(90):
    def draw():
        return Q(rng.randrange(-15,16),rng.randrange(1,8))
    L = [[draw() for _ in range(3)] for _ in range(3)]
    P = [[i,Q(0),Q(0)] for i in (Q(1),draw(),draw())]
    H,m,lam = tr(L),draw(),draw()
    X = tr(mul(P,L))
    Lp = add((-H,L),(-lam,ID),(-m,P))
    Pp = add((2*X,P),(-2,mul(L,P)))
    powers = [ID,L,mul(L,L),mul(L,mul(L,L))]
    ts = [tr(mul(P,A)) for A in powers]
    for j in (1,2):
        dt = tr(mul(Pp,powers[j]))+sum(tr(mul(mul(P,powers[i]),mul(Lp,powers[j-1-i])))
                                       for i in range(j))
        assert 2*ts[j+1] == (2*X-j*H)*ts[j]-j*(lam+m)*ts[j-1]-dt
    e2 = (H*H-tr(powers[2]))/2
    assert det(L) == ts[3]-H*ts[2]+e2*X
    de = sum(det([Lp[i] if j==i else L[j] for j in range(3)]) for i in range(3))
    assert de+3*H*det(L)+lam*e2+m*(ts[2]-H*X+e2) == 0
print("PASS 90 projector recurrences and determinant evolutions")
