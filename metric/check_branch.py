"""Pointwise linear trace and higher-order checks for branch.md."""
from fractions import Fraction as F
from random import Random

if not __debug__:
    raise RuntimeError("Use Python without -O.")

rng = Random(173)
def rational():
    return F(rng.randint(-12,12),rng.randint(1,10))

for i in range(256):
    L,psi,T = (rational() for _ in range(3))
    A = F((-1)**i)*(1+abs(rational()))
    mass2 = (1/(2*A)-4*L)/3
    box = mass2*psi
    R = 4*L+T
    deltaE = psi*R+3*box-psi*T
    assert psi == 2*A*deltaE
    assert -deltaE+4*L*psi+3*box == 0
    # For H=E^n with n>=3 the trace source in one inertial jet is
    # R n E^(n-1) + 3 box(n E^(n-1)) - T n E^(n-1) - 2 E^n.
    E,first,second = (rational() for _ in range(3))
    R = E+4*L+T
    for n in range(3,11):
        H1,H2,H3 = n*E**(n-1),n*(n-1)*E**(n-2),n*(n-1)*(n-2)*E**(n-3)
        U = n*E**(n-3)
        U1 = n*(n-3)*E**(n-4) if n>=4 else F(0)
        U2 = n*(n-3)*(n-4)*E**(n-5) if n>=5 else F(0)
        for sign in (1,-1):
            direct = sign*(H2*second+H3*first**2)
            expand = sign*(2*U*(first**2+E*second)+4*E*U1*first**2+
                           E*E*(U1*second+U2*first**2))
            assert direct == expand
            assert R*H1-T*H1-2*E**n == 4*L*H1+(n-2)*E**n
print("Conformal scalar and trace equation:",256,"signed rational samples")
print("Trace product rule for powers 3 to 10:",256*8*2,"directional jets")
