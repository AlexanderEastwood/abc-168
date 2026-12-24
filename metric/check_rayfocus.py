"""Peak elimination, complementary minimum, and affine coefficient."""
from fractions import Fraction as Q
from random import Random

if not __debug__:
    raise RuntimeError("Use Python without -O.")

rng = Random(577)

def positive():
    return Q(rng.randint(1, 151),rng.randint(1, 67))

for _ in range(256):
    D,B,S,R,Om2=[positive() for _ in range(5)]
    A=(S*B)**3/(54*D**2)
    v=S*B/(3*D)
    assert v**3==2*A/D and S==3*D*v/B
    assert S*B-6*D*v == -S*B
    a0,a1,a2,d=[positive() for _ in range(4)]
    p=a0+a1*d+a2*d*d/2-D*d**3
    dp=a1+a2*d-3*D*d*d
    assert p-d*dp/2 == a0+a1*d/2+D*d**3/2
    # A positive complementary block with a prescribed reduced Hessian.
    b,c,f,g,h=[positive() for _ in range(5)]
    a=-S*B + b*b/f + c*c/g
    def value(x,y):
        return a+2*b*x+2*c*y+f*x*x+g*y*y
    assert value(-b/f,-c/g)==-S*B
    assert value(-b/f+h,-c/g-h)==-S*B+(f+g)*h*h
    gap=S*B/Om2
    rate=2/(v*v*Om2*R)
    assert gap/rate==3*R*A
    assert (gap/rate)/(2*A*R)==Q(3,2)

print("Peak elimination, Hessian reduction and affine ratio 3/2: 256 rational tests")

"""Numerical cross-check of a q=3 node. Local launches at the limiting radius.
Standard-library floating point only. This is a diagnostic, not a proof.
"""
import math as m
q=3
lo,hi=1,1.25
for _ in range(62):
    C=(lo+hi)/2
    if C*C+C/(q+C)>1.5:
        hi=C
    else:
        lo=C
J=C/(q+C)
a0=J-1
om=m.sqrt(q*C+a0*a0/2-C*C/4)
L0=m.pi/om
R=m.exp(-C*L0)
A=(1-R)/(2*C)
B=L0/2
s=C/2
I=(1+m.sqrt(R))*3*om/4*(1/(om*om+s*s)-1/(9*om*om+s*s))
D=I*(q*q*C/6+a0*q*J/4-a0*C/12)
S=(54*D*D*A)**(1/3)/B
v0=S*B/(3*D)
def run(eps,n,xinit=0.0,Winit=0.0,return_only=False):
    # Clock and ray move on a common node.
    d=eps**(2/3)
    def rhs(state):
        x,W,c,e,t,z,p,h,g,u,Jn,Kn,r,rp,b,bp,r2,rp2,b2,bp2=state
        j=J*m.exp(q*x)
        a=W+j-1
        mu=q*(q+c)*j+a*a/2
        # z=(x_ray-x)/d, p=z', h=H/d^2, g=log affine rate.
        shift=q*d*z
        if abs(shift)<0.01:
            # (exp(s)-1-s)/s^2 through degree six, avoiding cancellation.
            tail=1/720+shift*(1/5040+shift/40320)
            fac=1/2+shift*(1/6+shift*(1/24+shift*(1/120+shift*tail)))
            rem=j*(q*z)**2*fac
        else:
            rem=j*(m.expm1(shift)-shift)/d**2
        delta=j*m.expm1(shift)/d
        m1=a*z+d*(rem/q+h)
        cg=c+d*m1/2
        ag=a+d*(p+delta)
        mug=q*(q+cg)*(j+d*delta)+ag*ag/2
        force=-q*delta-cg*(p+delta)-a*m1/2
        height=(p*p-(e/d)**2)/2-rem*(1+c/q)-m1*m1/4-c*h
        return (W,-q*j-c*a,(e*e+W*a)/2,-c*e,e,
                p,force,height,cg,m.exp(-g),Kn,-cg*Kn-mug*Jn,
                rp,-c*rp-mu*r-e*a*b/2,bp,-c*bp-e*(e*b+a*r)/2,
                rp2,-c*rp2-mu*r2-e*a*b2/2,bp2,-c*bp2-e*(e*b2+a*r2)/2)
    def integrate(v,L):
        cinit=m.sqrt(C*C-J*m.expm1(q*xinit)-(eps*eps+Winit*Winit)/2)
        y=[xinit,Winit,cinit,eps,0,0,v,0,0,0,0,1,0,1,0,0,0,0,0,1]
        dt=L/n
        for _ in range(n):
            a=rhs(y)
            b=rhs([x+dt*t/2 for x,t in zip(y,a)])
            c=rhs([x+dt*t/2 for x,t in zip(y,b)])
            f=rhs([x+dt*t for x,t in zip(y,c)])
            y=[x+dt*(i+k+2*(j+l))/6 for x,i,j,l,k in zip(y,a,b,c,f)]
        return y
    v=v0*om
    L=L0-S*B*d/om**2
    for _ in range(7):
        y=integrate(v,L)
        # Endpoint variation in v via null Euler equation.
        z=y[5]
        h=y[7]
        p=y[6]
        if max(abs(z),abs(h))<1e-13: break
        Jn=y[10]
        # h_v=p z_v along a null geodesic.
        dt=(p*z-h)/(rhs(y)[7]-p*p)
        v+=(-z-p*dt)/Jn
        L+=dt
    else:
        # Keep the endpoint in sync with the last Newton update.
        y=integrate(v,L)
    assert max(abs(y[5]),abs(y[7]))<1e-11
    e=y[3]
    T=y[4]
    p=y[6]
    F=m.exp(y[8])*(e*e+(p*d)**2)*eps/(e*(eps*eps+(v*d)**2))
    ang=2*(m.atan(e/abs(p*d))+m.atan(eps/(v*d)))
    if return_only == "axis":
        return F,2*m.atan(eps/(v*d)),2*m.atan(e/(p*d)),e,y[0],y[1]
    if return_only:
        return F,ang,e,y[0],y[1]
    t=L
    for _ in range(4):
        w=integrate(v,t)
        t-=w[10]/w[11]
    dlam=(y[9]-w[9])*(eps*eps+(v*d)**2)/(2*eps)
    t=L
    for _ in range(4):
        w=integrate(v,t)
        r,rp,b,bp,r2,rp2,b2,bp2=w[12:]
        t-=(r*b2-b*r2)/(rp*b2+r*bp2-bp*r2-b*rp2)
    G=w[4]-T
    return F,(1+m.sqrt(F))**2*G/(T*ang*ang),F*dlam/T

if not __debug__:
    raise RuntimeError("Use Python without -O.")

print("Initial rate     Frequency gain     Angle ratio     Affine ratio")
for e in [1e-2,1e-4,1e-6,1e-8]:
    coarse=run(e,600)
    fine=run(e,1200)
    assert max(abs(x-y) for x,y in zip(coarse,fine)) < 2e-5
    print(f"{e:.0e}"+ "".join(f"{x:16.5f}" for x in fine))
assert abs(fine[0]-1/R)<5e-5
assert abs(fine[1]-.75)<2e-5
assert abs(fine[2]-1.5)<2e-5


def three_returns(eps,n):
    # Nonzero initial position and velocity offsets. Subsequent launches
    # inherit the actual clock state at the preceding shooting endpoint.
    x,W=0.04*m.sqrt(eps),-0.05*m.sqrt(eps)
    gains=[]
    for i in range(3):
        F,angle,eps,x,W=run(eps,n,x,W,True)
        gains.append(F)
        if i==0:
            first_angle=angle
    a,b,c=[1/f for f in gains]
    numerator=b-c+m.sqrt(a)*(a-b)
    denominator=(1-a)*(1-a**(2/3))*(a**(2/3)+m.sqrt(a))
    return (1+m.sqrt(gains[0]))**2*numerator/(denominator*first_angle**2)

print("Initial rate     Three-return ratio")
for e in [1e-3,1e-5,1e-7,1e-8]:
    coarse=three_returns(e,600)
    fine=three_returns(e,1200)
    assert abs(coarse-fine)<2e-5
    print(f"{e:.0e}{fine:24.6f}")
assert abs(fine-1.25)<5e-5
