"""Exact tests for the large deformation and the universal ratio."""
from fractions import Fraction as F
from random import Random

if not __debug__:
    raise RuntimeError("Use Python without -O.")

rng = Random(173)
def sample():
    return F(rng.randint(-11,11),rng.randint(1,11))

def energy(j,h,W,hp):
    return F(3,2)-j-(h-2)**2/4+W*W/2+(j-1)*W-hp

for i in range(512):
    c,d,phi = (abs(sample()) for _ in range(3))
    W,hp,phip,H,Hp = (sample() for _ in range(5))
    j,m,n = (abs(sample()) for _ in range(3))
    Wp = -m-c*(j-1+W)
    h = 2+2*c
    w = d*phi
    # Higher Taylor remainders of j and its antiderivative are nonnegative.
    Rj = n*w*w/2+abs(sample())*w**3
    RP = m*w*w/2+abs(sample())*w**3
    J = j+m*w+Rj
    B = (j-1)*w+RP+d*W*phi+d*d*H
    X = W+d*phip
    Bp = (J-1)*X-(j-1)*W+d*(Wp*phi+W*phip)+d*d*Hp
    diff = energy(J,h+B,X,hp+Bp)-energy(j,h,W,hp)
    free = d*d*(phip**2/2-Hp-c*H)
    assert diff == free-Rj-c*RP-B*B/4
    assert diff <= free-(n+c*m)*w*w/2
    # Cross term removed by an exact derivative in the weighted integral.
    f,fp,cp = (sample() for _ in range(3))
    total = cp*f*f/2+c*f*fp
    assert (fp-c*f/2)**2+total == fp*fp+(c*c/4+cp/2)*f*f
print("Timelike deformation, convex remainder, weighted identity:",512,"rational jets")

# sqrt(6)>12/5.  pi<22/7.  Log 10 via positive atanh terms.
low = 2*sum(F(9,11)**(2*i+1)/(2*i+1) for i in range(8))
assert F(12,5)**2 < 6 and F(22,7)**2 < (F(12,5)-F(1,4))*low**2
print("One-tenth bound holds even with 8 terms in the log series")
