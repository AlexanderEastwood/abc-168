"""Sampled identities on 512 seeded rational jets. See causal.md for the proof."""
from fractions import Fraction as F
from random import Random

if not __debug__:
    raise RuntimeError("Use Python without -O.")

rng = Random(168)
def sample():
    return F(rng.randint(-40,40),rng.randint(1,9))

for i in range(512):
    sign = 1-2*(i%2)
    u = sign*(1+abs(sample()))
    h,hp,Q,Qx,Qy = (sample() for _ in range(5))
    v,c,ax,ay = h/u,Q/u,-Qy/u,Qx/u
    up = sign*u
    vp = (hp-sign*h)/u
    Xp = -sign
    norm = -2*up*vp+(c*c-v*v)/2*up*up+2*up*ax*Xp+Xp**2
    V = 3+Q*Q/2+2*Qy
    assert norm == V-(h-2)**2/2-2*sign*hp
    k,t,omega = 1+abs(sample()),sample(),sample()
    h = 2+sign*k*t
    hp = sign*k*(1+t*t)*omega
    assert -k*k/2-(h-2)**2/2-2*sign*hp == -k*k/2*(1+t*t)*(1+4*omega/k)

    # Gradient dual to du + d dv.
    B = abs(ax)+abs(ay)
    d = 1/((1+B**2)*(1+v**2))
    H = (c*c-v*v)/2
    U,X,Y = -d,ax*d,ay*d
    V = H*U+ax*X+ay*Y-1
    assert H*U-V+ax*X+ay*Y == 1 and -U == d
    assert ax*U+X == ay*U+Y == 0
    assert U+d*V == -2*d+(-H+ax**2+ay**2)*d**2 < 0
print("Both signs of u, timelike bridge and time covector:",512,"rational jets")
