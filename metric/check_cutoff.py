"""Exact polynomial identities in the causal window correction."""
from fractions import Fraction as F
from random import Random

if not __debug__:
    raise RuntimeError("Use without -O.")

rng=Random(208)
def sample():
    return F(rng.randint(-9,9),rng.randint(1,11))

def energy(c,j,Q,Qx,W,Yp,hp):
    # j=-Q_Y
    return F(3,2)-j+Q*Q/4-c*c+(W*W+Yp*Yp)/2+(j-1)*W+Qx*Yp-hp

for i in range(256):
    c,j,m,W,hp,w,wp,yp,Q,Qx,joff,P,Px,Py,H,Hp=[sample() for _ in range(16)]
    a=W+j-1
    Wp=-m-c*a
    U=P+W*w
    Up=Px*(W+wp)+Py*yp-(j-1)*W+Wp*w+W*wp
    e0=energy(c,j,F(0),0,W,0,hp)
    e=energy(c+(U+H)/2,joff,Q,Qx,W+wp,yp,hp+Up+Hp)
    value=e0+(wp*wp+yp*yp)/2-joff+j+Q*Q/4-c*U-U*U/4-Wp*w
    value+=(joff-1-Px)*(W+wp)+(Qx-Py)*yp
    assert e==-Hp-c*H-U*H/2-H*H/4+value

    # Second-order transverse expansion at a moving node.
    n=sample()
    k=n+c*m
    mu=k+a*a/2
    nu=k-j+j*j/2+W*j
    transverse=((n-j)/2+j*j/4+c*m/2+W*(-(n-j)/2+n/2))
    assert nu==2*transverse
    assert -mu/2==-n/2-c*m/2-a*a/4
print("Moving clock, null lift and quadratic coefficients:",256,"jets")

for i in range(100):
    C=1+F(i+1,500)
    j=F(3,2)-C*C
    a=j-1
    m=-C*a
    n=3*m+abs(sample())
    ell=3*n+abs(sample())
    mu=n+C*m+a*a/2
    omega2=mu-C*C/4
    assert omega2>0
    # H2=phi*phi'/2 along the limiting ground function.
    x,v=sample(),sample()
    xp2=-C*v-mu*x
    assert (v*v+x*xp2+C*x*v)/2==(v*v-mu*x*x)/2
    # Cubic cost before integration by parts: the dropped derivative
    # of b*phi^3 multiplies -a/12.
    raw=-(ell+C*n)*x**3/6-a*m*x**3/4-a*x*x*v/4
    D=(ell+C*n)/6+a*m/4-a*C/12
    assert D>0 and raw==-D*x**3-a*(C*x**3+3*x*x*v)/12
    sigma,B=abs(sample())+1,abs(sample())+1
    d=sigma*B/(3*D)
    assert sigma*B*d-3*D*d*d==0
    assert sigma*B*d*d/2-D*d**3==(sigma*B)**3/(54*D*D)

    # First variation of V. Dynamic y and y' are arbitrary.
    delta_c=a*x/2
    delta_a=m*x+v
    delta_k=(ell+C*n)*x+m*delta_c
    delta_V=delta_k+a*delta_a-C*delta_c/2-a*v/4
    D1=ell+C*n+3*a*m/2-C*a/4
    assert D1>0 and delta_V==D1*x+3*a*v/4

    # Ordered pairs represent u+v*r modulo r^2+C*r+mu=0.
    def mul(x,y):
        return (x[0]*y[0]-mu*x[1]*y[1],
                x[0]*y[1]+x[1]*y[0]-C*x[1]*y[1])
    p=mul((C,-1),(4*D1,3*a))
    q=mul((0,1),(0,1))
    assert p[1]-a*q[1]==7*a*C-4*D1<0
    assert p[0]-a*(q[0]+4*omega2)==4*C*D1+a*C*C
print("Cubic peak, weighted derivative, nonzero oscillatory response:",100,"fixtures")

# Section 7. Moving radial and transverse entries have the correct trace.
for i in range(100):
    j,m,n,W,c=[sample() for _ in range(5)]
    k=n+c*m
    mu=k+(W+j-1)**2/2
    nu=k-j+j*j/2+W*j
    assert mu-nu==(W-1)**2/2
print("Radial and transverse tidal trace:",100,"moving fixtures")

# Section 9. First four Pell weights for the fundamental q=3 sequence.
qs=(3,17,99,577)
weights=[]
for q in qs:
    value=F(1)
    for other in qs:
        if q!=other:
            value/=q-other
    weights.append(value)
moments=[sum(v*q**r for v,q in zip(weights,qs)) for r in range(21)]
assert moments[:4]==[0,0,0,1]
coeffs=[0,0,0,1]+[0]*17
for q in qs:
    for r in range(1,len(coeffs)):
        coeffs[r]+=q*coeffs[r-1]
assert moments==coeffs and min(moments[3:])==1
print("Four-mode perturbation moments match the generating function through degree 20")
