"""Algebra and front coefficients for a non-comoving Ricci observer."""
from fractions import Fraction as F
from itertools import product
from math import asinh, exp, isclose, sqrt


if not __debug__:
    raise SystemExit("Use Python without -O.")


def check_background():
    total = 0
    for lam, mass, ell2, scale, p, L2 in product(
            (F(-1, 12), F(0), F(1, 8)), (F(-1, 4), F(0), F(3, 2)),
            (F(1, 3), F(2)), (F(2), F(3)), (F(-2), F(0), F(1)), (F(0), F(5))):
        K = ell2/scale**2
        coeff = []
        points = []
        for radius in (F(2), F(3), F(4)):
            a = radius
            f = scale**2 + mass/a - scale**2*ell2/(2*a**2) + lam*a*a/3
            df = -mass/a**2 + scale**2*ell2/a**3 + 2*lam*a/3
            ddf = 2*mass/a**3 - 3*scale**2*ell2/a**4 + 2*lam/3
            assert f > 0
            base = ddf/2 + df/a
            angular = f/a**2 + df/a
            R = 2*(base+angular)
            P = (R-4*lam)/2
            assert P == (scale/a)**2
            points.append((R, base))
            omega2 = 1+L2/a**2
            H2 = (f+p**2/omega2)/a**2
            obs = (H2-P+K*P**2/2-lam/3)/P
            coeff.append((scale/a*omega2, obs*omega2))
            # Check the sheared flat slice using H_z divided by H_i.
            density = scale**2*(1/a**2+ell2/(2*a**4))
            e2 = F(1, 16)
            Hi2 = f/a**2
            ratio = a*df/(2*f)+e2/(2*Hi2)
            assert Hi2-e2+2*Hi2*ratio == density+lam
        (x,y),(z,w),(v,b) = points
        s1, s2 = (y-w)/(x-z), (w-b)/(z-v)
        quad = (s1-s2)/(x-v)
        linear = s1-quad*(x+z)
        assert -8*quad == K and -linear/(8*quad) == lam
        (x,y),(z,w) = coeff[:2]
        assert (y-w)/(x-z) == mass/scale**3
        assert (x*w-z*y)/(x-z) == p*p/scale**2
        total += 1
    print("PASS", total, "background fits with variable Lambda and both momenta")


def check_sign():
    total = coincidences = 0
    for beta, z, q in product(
            (F(-3, 4), F(1, 6), F(3, 5), F(0)),
            (F(-1, 5), F(0), F(1, 3), F(2)), (F(1, 10), F(1), F(3))):
        c = 1/(1+2*q)
        d_c = 2*c*(1-c)
        dbeta = -z*beta*(1-beta**2)
        for y in (F(0), -c/2, F(4, 3), z*(1+beta)):
            # Calculate all quantities by differentiating the uncompressed ODE.
            B = F(7, 5)
            source = B*(y+c)
            dB = source-c*B
            ddB = -2*c*source-d_c*B-c*dB
            F0 = (1-beta)*dB/B
            F1 = (1-beta)*(ddB/B-(dB/B)**2)-dbeta*dB/B
            # l is proportional to (1+beta)/(sqrt(f)*sqrt(1-beta^2)).
            log_l_slope = dbeta/(1+beta)-z+dbeta*beta/(1-beta**2)
            L1 = log_l_slope+dB/B
            def slopes(b):
                return (-z*(1+b)+F0/(1-b),
                        z*b*(1+b)*F0-F0**2/(1-b)-3*c*F0-2*c*(1-b))
            assert slopes(beta) == (L1, F1)
            if beta:
                assert slopes(-beta) != slopes(beta)
                if slopes(-beta)[0] == L1:
                    assert slopes(beta)[1]-slopes(-beta)[1] == 4*beta*c
                    coincidences += 1
            total += 1
    assert coincidences > 0
    print("PASS", total, "velocity slope tests including", coincidences,
          "ties in the first slope")


def check_front():
    total = 0
    for n, k, l, ell, a, J in product(
            range(-7, 8), (F(2, 3), F(3, 4)), (F(2, 3), F(6, 5)),
            (F(1, 3), F(4, 5)), (F(3), F(4)), (F(1, 9), F(-1, 5))):
        t = F(n, 6)
        cc, ss = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        C, S = cc**2-ss**2, 2*cc*ss
        assert C and C*C+S*S == 1
        beta = (l-k)/(l+k)
        q = ell**2/a**2
        c = 1/(1+2*q)
        M = a*2
        x_u = F(7, 9)
        H = (k+l)*x_u
        B = F(5, 3)
        B_u = c*M/(2*k*l*a**4)-c*x_u*B
        I = 13*J
        chi_v, chi_u = -C*B*I, -C*B_u*J
        delta = -C*B*J
        bplus = ell*abs(l*chi_v)
        bminus = ell**2*l*k*chi_v*chi_u/bplus
        d = ell**2*M*abs(I)/a**4
        int_d = d/(13*l)
        int_bplus = bplus/(13*l)
        assert 2*bminus/(H*int_bplus) == (1-beta)*B_u/(x_u*B)
        assert bplus/d == abs(C)/ell*l*B*a**3/2
        eta = H*(1-beta)*c/2
        w = 2*q*S*delta
        X = 2*abs(bminus+eta*int_bplus)/(c*int_d)
        Y = abs(w)/(2*q*ell*abs(delta))
        assert X == abs(C)/ell and Y == abs(S)/ell
        assert X**2/(X**2+Y**2) == C*C
        total += 1
    print("PASS", total, "boosted wavefront coefficients and signed pulses")


def check_integrals():
    for ell, a_i, a in product((.25, 2.), (1., 1.5), (2., 3., 7.)):
        D = sqrt(2)*ell
        s0 = (asinh(D/a_i)-asinh(D/a))/D
        # Independent composite Simpson integration.
        count = 2048
        h = (a-a_i)/count
        value = 0.
        for i in range(count+1):
            r = a_i+i*h
            weight = 1 if i in (0, count) else 2+2*(i % 2)
            value += weight/(r*sqrt(r*r+D*D))
        assert isclose(h*value/3, s0, rel_tol=1e-10)
    # An infinitely flat edge with E2 = v^6 exp(-1/v).
    for j in range(2, 8):
        v = 2.**(-j)
        w = exp(-1/v)
        E2, E1 = w*v**6, w*(v**4+6*v**5)
        E = w*(v**2+10*v**3+30*v**4)
        assert 0 < E1**2 <= 2*E*E2
        assert E2/(v*E1) < v and E1/(v*E) < v
    print("PASS 12 launch integrals and 6 flat-edge ratios")


if __name__ == '__main__':
    check_background()
    check_sign()
    check_front()
    check_integrals()
