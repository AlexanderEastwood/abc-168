"""Exact endpoint angle and leading coefficient tests for flash.md."""
from fractions import Fraction as Q
from random import Random

if not __debug__:
    raise RuntimeError("Use Python without -O.")

rng = Random(168)
def positive():
    return Q(rng.randint(1, 119), rng.randint(1, 71))

for _ in range(256):
    e, p, a, b = [positive() for _ in range(4)]
    speed2 = a*a + b*b
    Hp = (speed2-e*e)/2
    omega = p*(e+Hp/e)
    axis = omega-p*e
    assert axis*axis + p*p*speed2 == omega*omega
    assert (omega-axis)/(omega+axis) == e*e/speed2

    D, B, S, Omega = [positive() for _ in range(4)]
    v = S*B/(3*D)
    A = S**3*B**3/(54*D**2)
    r = 1/(1+positive())  # sqrt(R)
    R = r*r
    # Leading coefficients after powers of epsilon are removed.
    transverse = Omega*v
    w_out = transverse**2/2
    w_in = (1/R)*(r*transverse)**2/(2*R)
    assert w_in/w_out == 1/R
    angle_out = 2/transverse
    angle_in = 2*R/(r*transverse)
    assert angle_in/angle_out == r
    gap = R*B*S/Omega**2
    elapsed = 2*A
    assert gap/(elapsed*angle_in**2) == Q(3,4)
    assert (1+1/r)**2*gap/(elapsed*(angle_out+angle_in)**2) == Q(3,4)

print("Null endpoint energy, angle and frequency gain: 256 rational tests")
print("Both limiting time ratios reduce to 3/4: 256 rational tests")

# Three consecutive returns in flash.md, section 4.
from fractions import Fraction as Q
from random import Random

if not __debug__:
    raise RuntimeError("Use Python without -O.")

def check_three_returns():
    rng = Random(3168)
    def pos():
        return Q(rng.randint(1, 79), rng.randint(1, 59))

    for _ in range(256):
        # Choose R with rational square and cube roots.
        t = 1 / (1 + pos())
        R, root, decay = t**6, t**3, t**4
        C, gap, amplitude = pos(), pos(), pos()
        A = (1-R)/(2*C)
        # L correction is -gap * epsilon^(2/3), epsilon' ~ -C epsilon.
        span = C*gap
        derivative = Q(2, 3)*C*gap
        drift = R*(span + derivative)

        def filtered(a, b):
            u, v, w = (R + a*(-root)**i + b*decay**i for i in range(3))
            return v-w + root*(u-v)

        assert filtered(amplitude, 0) == 0
        numerator = filtered(amplitude, drift)
        assert numerator == drift*(1-decay)*(decay+root)
        # Coefficients after removing epsilon^(2/3), using section 3.
        angle_squared = (1+1/root)**2 * R*gap/(2*A) / Q(3, 4)
        scale = (1-R)*(1-decay)*(decay+root)
        assert (1+1/root)**2*numerator/(angle_squared*scale) == Q(5, 4)

check_three_returns()
print("Three-return cancellation and ratio 5/4: 256 rational tests")
