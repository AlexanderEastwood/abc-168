"""Algebra checks for diameter.md. No integration of near-singular clocks."""
from fractions import Fraction as F
from random import Random

if not __debug__:
    raise RuntimeError("Use without -O.")

rng=Random(168)
def sample():
    return F(rng.randint(-12,12), rng.randint(1,12))


def metric(j,Q,M,xp,yp,h,hp):
    return F(3,2)-j+Q*Q/4-(h-2)**2/4+(xp*xp+yp*yp)/2+(j-1)*xp+M*yp-hp


# Quadratic jet at the limiting orbit by substitution.
# c here is a rational fixture. m=c*(1-j) cancels the linear term.
class Jet:
    def __init__(self,u,v=0,w=0):
        self.a,self.b,self.c=F(u),F(v),F(w)
    def __mul__(self,y):
        p=jet(y)
        return Jet(self.a*p.a,self.a*p.b+self.b*p.a,
                   self.a*p.c+self.b*p.b+self.c*p.a)
    __rmul__=__mul__
    def __add__(self,y):
        p=jet(y)
        return Jet(self.a+p.a,self.b+p.b,self.c+p.c)
    __radd__=__add__
    def __neg__(self):
        return Jet(-self.a,-self.b,-self.c)
    def __sub__(self,y):
        return self+(-y)
    def __rsub__(self,y):
        return (-self)+y
    def __truediv__(self,y):
        return self*F(1,y)
    def __pow__(self,y):
        assert y==2
        return self*self


def jet(y):
    return y if isinstance(y,Jet) else Jet(y)


for i in range(128):
    c=1+F(1+i%22,100)
    j=F(3,2)-c*c
    m=c*(1-j)
    n=3*m+abs(sample())
    mu=n+c*m+(j-1)**2/2
    x,y,xp,yp,H,Hp=[sample() for _ in range(6)]
    J=Jet(j,m*x,(n*x*x-(n-j)*y*y)/2)
    Q=Jet(0,-j*y,-m*x*y)
    M=Jet(0,-m*y,-n*x*y)
    h=Jet(2+2*c,(j-1)*x,m*(x*x-y*y)/2+H)
    hp=Jet(0,(j-1)*xp,m*(x*xp-y*yp)+Hp)
    E=metric(J,Q,M,Jet(0,xp),Jet(0,yp),h,hp)
    assert E.a==E.b==0
    assert E.c==-Hp-c*H+(xp*xp+yp*yp-mu*x*x+(mu-F(1,2))*y*y)/2
print("Full transverse metric jet:",128,"fixtures")

for i in range(512):
    y=abs(sample())
    yp,lam=sample(),abs(sample())
    c=1+abs(sample())
    a=sample()
    a/=1+abs(a)
    w=y+y*y/4
    wp=(1+y/2)*yp
    wpp=(1+y/2)*(-c*yp-lam*y)+yp*yp/2
    H=wp*w/2
    Hp=(wp*wp+w*wpp)/2
    assert (1+y/2)**2==1+w
    assert wp*wp/2-Hp-c*H==lam*w*(y+y*y/2)/2-w*yp*yp/4
    assert y+y*y/2<=w+w*w/4
    if w<=1:
        assert w*w*abs(wp)/4<=w*yp*yp/8+w**3/4
    # A weighted Taylor sum, through sixth order. Higher terms
    # in the bounds used here have the same sign as the last one.
    m=n=Rj=Rp=F(0)
    for q in (3,17,99,577):
        coeff=abs(sample())+F(1,3)
        m+=coeff*q
        n+=coeff*q*q
        term=q*w
        for h in range(2,7):
            term*=q*w/h
            Rj+=coeff*term
            Rp+=coeff*term/q
    k=n+c*m
    mu=k+a*a/2
    assert k>F(5,2) and k>=4*m
    assert Rj+c*Rp>=k*(w*w+w**3)/2
    if w<=1:
        assert Rj+c*Rp-w*(Rp-m*w*w/2)/2>=k*w*w/2+(k/2-m/4)*w**3
    energy=mu*w*(y+y*y/2)/2-w*yp*yp/4-Rj-c*Rp-(a*w+Rp+H)**2/4
    assert energy<=-w**3/4-w*yp*yp/8
    assert mu/8-k/2+m/2+F(1,4)<=-k/4+F(5,16)<-F(1,4)
print("Bent sine identity, positive remainders and strict margins:",512,"fixtures")
assert F(22,7)**2<4*F(11,4)
print("Limiting log span is less than two")
