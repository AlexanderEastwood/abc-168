"""Exact checks for focus.md. No floating-point evaluation or external packages."""
from fractions import Fraction as F
from itertools import product
from math import isqrt

if not __debug__:
    raise SystemExit("Checks require assertions.")


def point_jet(c, Q, b, jxx, bxx):
    # Solve the constraint and the two fixed-point equations at e=W=P=0.
    # The free jet entries obey the curl field equation and its derivatives.
    j = F(3, 2)+Q*Q/4-c*c
    jx, bx = Q*b/2-c*(j-1), Q*(1-j/2)-c*b
    jy, by, jxy, bxy = bx-Q, -jx, bxx-b, -jxx
    assert c*(1-j)-jx+Q*b/2 == -c*b-bx+Q*(1-j/2) == 0
    dc = [(-jx+Q*b/2)/(2*c), (-jy-Q*j/2)/(2*c)]
    assert dc == [(j-1)/2, b/2]
    # Differentiate the acceleration, with its negative sign.
    grad = [b, -j]
    A = [[jx, jy], [bx, by]]
    Ax = [[jxx, jxy], [bxx, bxy]]
    D = [[dc[k]*(j-1)+c*A[0][k]+Ax[0][k]-grad[k]*b/2-Q*A[1][k]/2
          for k in range(2)],
         [dc[k]*b+c*A[1][k]+Ax[1][k]+grad[k]*(j/2-1)+Q*A[0][k]/2
          for k in range(2)]]
    # Independently construct the symmetric tidal block.
    hess = [[bx, by], [by, -jy]]
    d = [j-1, b]
    Rv = [0, -1]
    R = [[0, -1], [1, 0]]
    H = [[F(0)]*2 for _ in range(2)]
    for i, k in product(range(2), repeat=2):
        H[i][k] = ((Ax[i][k]+Ax[k][i]+c*(A[i][k]+A[k][i]))/2
                   -(grad[i]*grad[k]+Q*hess[i][k])/2
                   +Q*Q*(i == k)/4+d[i]*d[k]/2
                   +(grad[i]*Rv[k]+grad[k]*Rv[i])/2)
        assert D[i][k] == H[i][k]-Q*Q*(i == k)/4+c*Q*R[i][k]/2
    assert H[0][0]+H[1][1] == F(1, 2)
    assert H[0][1] == H[1][0]
    for r in map(F, range(-3, 4)):
        z = r*(r+c)
        det = ((D[0][0]+z)*(D[1][1]+z)
               -(D[0][1]-Q*r)*(D[1][0]+Q*r))
        assert det == (z*z+(1+Q*Q)*z/2
                       +D[0][0]*D[1][1]-D[0][1]*D[1][0])


def sqrt_bounds(x):
    n = 10**15
    a = isqrt(x.numerator*n*n//x.denominator)
    assert a*a <= x*n*n < (a+1)**2
    return F(a, n), F(a+1, n)


def pi_bounds():
    # arctan(1/z) via alternating series.
    def arctan(z):
        v = sum(F((-1)**k, (2*k+1)*z**(2*k+1)) for k in range(12))
        return v, v+F(1, 25*z**25)
    a, b = arctan(5)
    c, d = arctan(239)
    # Verify the tangent identity by (5+i)^4(239-i) = positive*(1+i).
    x, y = 1, 0
    for _ in range(4):
        x, y = 5*x-y, x+5*y
    assert 239*x+y == 239*y-x > 0
    assert 4*a-d > 0 and 4*b-c < 1
    return 16*a-4*d, 16*b-4*c


def exp_minus(x, n):
    # Even n gives upper bound, odd n gives lower, by Taylor remainder.
    y = F(1)
    for i in range(n, 0, -1):
        y = 1-x*y/i
    return y


def show(lo, hi):
    n = 100000
    k = (lo*n).__floor__()
    assert k < lo*n < hi*n < k+1
    return f"({k},{k+1})/100000"


def nodal(q):
    lo, hi = F(1), F(5, 4)
    for _ in range(80):
        m = (lo+hi)/2
        if m*m+m/(m+q) < F(3, 2):
            lo = m
        else:
            hi = m
    assert lo*lo+lo/(lo+q) < F(3, 2) <= hi*hi+hi/(hi+q)
    jmin, jmax = lo/(lo+q), hi/(hi+q)
    klow = q*lo+jmax*jmax/2-jmax
    khigh = q*hi+jmin*jmin/2-jmin
    wmin = sqrt_bounds((klow+F(1, 2))/hi**2-F(1, 4))[0]
    wmax = sqrt_bounds((khigh+F(1, 2))/lo**2-F(1, 4))[1]
    pmin = sqrt_bounds(klow/hi**2+F(1, 4))[0]-F(1, 2)
    pmax = sqrt_bounds(khigh/lo**2+F(1, 4))[1]-F(1, 2)
    assert pmin > 1
    pilo, pihi = pi_bounds()
    gap = show(exp_minus(pihi/wmin, 29), exp_minus(pilo/wmax, 30))
    count = show(wmin/(pihi*pmax), wmax/(pilo*pmin))
    print(f"q={q} ratio in {gap}, log-count coefficient in {count}")


if __name__ == "__main__":
    cases = 0
    for terms in product((F(1), F(4, 3)), (F(0), F(3, 5), F(-2)),
                         (F(-1, 4), F(0), F(2)), (F(7), F(-5)), (F(0), F(9, 8))):
        point_jet(*terms)
        cases += 1
    print("Fixed-point jets:", cases, "characteristic evaluations:", 7*cases)
    for weight in (3, 17, 99, 577, 3363):
        nodal(weight)

# Finite launch errors: balance exp(-ct/2) and |delta| exp(lambda t).
from fractions import Fraction
for p in (Fraction(7,6), Fraction(13,4), Fraction(17,2)):
    scale = 1 / (p+Fraction(1,2))
    assert scale/2 == 1-p*scale == 1/(2*p+1)
    assert scale < 1/p
for cstar, curl in [(Fraction(9,8), Fraction(-2,3)),
                           (Fraction(6,5), Fraction(3,2))]:
    I = 1/(2*cstar**2)
    beta = curl/(2*cstar)
    assert I*(1+curl**2) == I+2*beta**2
print("Angular error balance and gyroscope consistency identities passed")

# Synthetic data with known limits. Check reconstruction and first-gap rule.
from math import exp, log, pi, sqrt

for p, c, Q in [(1.2,1.1,0.), (1.7,1.2,-0.26), (3.2,1.14,0.37)]:
    I = 1/(2*c*c)
    beta = Q/(2*c)
    omega = sqrt(p*(p+1)+I+2*beta**2-0.25)
    ratio = exp(-pi/omega)
    gaps = [(1-ratio)*ratio**n for n in range(150)]
    for h in (1e-3, 1e-5, 1e-7):
        eta = h**2
        # Event times have alternating errors. Work with differences.
        obs = [x-2*eta*(-1)**n for n,x in enumerate(gaps)]
        i = next(i for i,x in enumerate(obs) if x <= h)
        assert gaps[i] > ratio*(h-2*eta) and gaps[i] <= h+2*eta
        r = obs[i+1]/obs[i]
        trace = I/ratio**(2*i)
        Ihat = obs[i]**2*trace/(1-r)**2
        v = ratio**(0.5-p)
        angle = pi*beta/omega
        ohat = -pi/log(r)
        phat = 0.5-log(v)/log(r)
        bhat = angle*ohat/pi
        Qhat = 2*bhat/sqrt(2*Ihat)
        # Finite examples only. This constant is not a theoretical bound.
        assert max(abs(phat-p), abs(Ihat-I), abs(ohat-omega), abs(Qhat-Q)) < 300*h
print("First-gap selection and signed inversion: nine synthetic examples")
