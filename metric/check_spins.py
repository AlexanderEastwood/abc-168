"""Independent checks for the paired spin comparisons. Standard library only."""
from fractions import Fraction
from itertools import product
from math import comb, cos, fsum, isclose, pi, sin, sqrt

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def spin(q):
    w, x, y, z = q
    return (complex(w, x), complex(y, z), complex(-y, z), complex(w, -x))


def rotation(q):
    # Homogeneous quaternion rotation numerator in a fixed basis
    w, x, y, z = q
    return (w*w+x*x-y*y-z*z, 2*(x*y-w*z), 2*(x*z+w*y),
            2*(x*y+w*z), w*w-x*x+y*y-z*z, 2*(y*z-w*x),
            2*(x*z-w*y), 2*(y*z+w*x), w*w-x*x-y*y+z*z)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def pairs():
    qs = [q for q in product(range(-1, 2), repeat=4) if any(q)]
    for q, p in product(qs, repeat=2):
        a, b, c, d = spin(q)
        e, f, g, h = spin(p)
        amp = (a*h + d*e - b*g - c*f)/2
        assert amp == dot(q, p)
        norm = dot(q, q)*dot(p, p)
        # The nine common source/detector axis choices give the products
        # of matching entries of the two rotation matrices, divided by norm.
        chi_num = dot(rotation(q), rotation(p))
        assert chi_num == 4*dot(q, p)**2 - norm
        assert 4*dot(q, p)**2 == norm + dot(rotation(q), rotation(tuple(-x for x in p)))
    print("PASS", len(qs)**2, "singlet amplitudes and common-axis statistics")


def postprocess():
    # Binary twirled effects aI+bT and (1-a)I-bT. Check the two
    # endpoint simulations and the stronger separable simulation.
    total = sep = 0
    for i, j, k in product(range(-12, 5), range(13), range(-4, 5)):
        c, a, b = [Fraction(v, 12) for v in (i, j, k)]
        if not (0 <= a+b <= 1 and 0 <= a-3*b <= 1):
            continue
        z0, z1 = a-b*c, a+3*b*c
        assert 0 <= z0 <= 1 and 0 <= z1 <= 1
        separable = 3*abs(c) <= 1 and 3*abs(b) <= min(a, 1-a)
        if separable:
            minus, plus = a-9*b*c, a+9*b*c
            assert 0 <= minus <= 1 and 0 <= plus <= 1
            sep += 1
        for u in range(5):
            x = Fraction(u, 4)
            truth = a+b*c*(4*x-1)
            assert (1-x)*z0+x*z1 == truth
            if separable:
                py = (1+(4*x-1)/9)/2
                assert 0 < py < 1
                assert (1-py)*minus+py*plus == truth
        total += 1
    print("PASS", total, "twirled binary tests including", sep, "separable simulations")


def close(a, b):
    assert isclose(a, b, abs_tol=2e-12, rel_tol=2e-12), (a, b)


def quadrature(L):
    # Haar radial integration. The sin(theta)^2 factor cancels the
    # character denominators. Resolve every frequency in the moments.
    n = 4*L+24
    w = [sqrt(2/(L+2))*sin(pi*(k+1)/(L+2)) for k in range(L+1)]
    close(dot(w, w), 1)
    c2 = c4 = mass = 0.0
    for i in range(1, n):
        theta = pi*i/n
        amp = fsum(a*sin((2*k+2)*theta) for k, a in enumerate(w))
        p = 2*amp**2/n
        mass += p
        c2 += p*cos(theta)**2
        c4 += p*cos(theta)**4
    close(mass, 1)
    return c2, c4


def comparisons():
    count = 0
    for L in list(range(21))+[35, 50, 81]:
        m = 2*L+1
        M = m+2
        for k in range(1, (M+1)//2):
            dim = M-2*k+1
            mult = comb(M, k)-comb(M, k-1)
            assert mult >= dim and mult*(M-k+1) == dim*comb(M, k)
        c2, c4 = quadrature(L)
        b = (1+2*cos(pi/(L+2)))/3
        close(4*c2-1, 3*b)
        assert b >= 1/3-1e-15
        for i in range(25):
            x = i/24
            mu, nu = x, x*x
            for depth in (1, 2):
                # One conjugation-invariant error multiplies a quaternion.
                # If its scalar is c and the original scalar is t, the
                # new one is tc + sqrt((1-c²)(1-t²)) Z, Z uniform on [-1,1].
                # The two-arm experiment has two independent such errors.
                mu, nu = (mu*c2+(1-mu)*(1-c2)/3,
                          nu*c4+2*(mu-nu)*(c2-c4)
                          +(1-2*mu+nu)*(1-2*c2+c4)/5)
                factor = b**depth
                close((1+(4*mu-1)/factor)/4, x)
                variance = (nu-mu*mu)/(factor*factor)
                bound = 9*(1-factor*factor)/(16*factor*factor)
                assert -2e-12 <= variance <= bound+2e-12
                count += 1
    print("PASS", count, "Haar moment and variance checks for one and two estimators")


if __name__ == "__main__":
    pairs()
    postprocess()
    comparisons()
