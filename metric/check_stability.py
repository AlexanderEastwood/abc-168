"""Exact local algebra for stability.md. All examples use rational numbers."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Checks require assertions.")


def reduced_jets():
    count = 0
    # Arbitrary Q jets with Q_xx + Q_YY = Q.
    for u, w, v, Xdot, Ydot, Q, j, b, jx, bx in product(
            (F(2), F(3)), (F(1, 3), F(4)), (F(3), F(8)),
            (F(-1, 2), F(0)), (F(-4), F(2)), (F(0), F(2, 7)),
            (F(-5), F(1, 4)), (F(2), F(-3)), (F(0), F(1)), (F(7), F(-1))):
        e = u/w
        W, P = 1+e*Xdot, e*Ydot
        c = u*v/2-1
        curl, A, B = Q/u, j/u, b/u
        Au, Bu = (jx-j)/u**2, (bx-b)/u**2
        field = (curl**2-v**2)/2
        dotw = v*w*w/2
        angular = A*Xdot+B*Ydot
        dotv = (1+Xdot**2+Ydot**2+field*w*w+2*w*angular)/(2*w)
        L = Xdot+w*A+u*(dotv-w*field-angular)-v*w
        ddX = -w*w*(Au+v*A/2-curl*B/2)+w*curl*Ydot
        ddY = -w*w*(Bu+v*B/2+curl*A/2)-w*curl*Xdot
        ed = e*(1-u*dotw/(w*w))
        Wd = ed*Xdot+e*e*ddX
        Pd = ed*Ydot+e*e*ddY
        cd = e*(w*v+u*dotv)/2
        assert 2*c*c == 3-2*j+Q*Q/2-W*W-P*P-e*e+2*L*e
        assert ed == -c*e
        assert Wd == -c*(W-1+j)-jx+Q*(P+b/2)
        assert Pd == -c*(P+b)-bx-Q*(W-1+j/2)
        Qd, jd = b*W-j*P, jx*W+(bx-Q)*P
        assert 4*c*cd == -2*jd+Q*Qd-2*W*Wd-2*P*Pd-2*e*ed+2*L*ed
        assert Xdot**2+Ydot**2 == ((W-1)**2+P**2)/(e*e)
        count += 1
    print("Cover jets, constraint derivative and Ricci checks:", count)


def node_linearization():
    count = 0
    for c in (F(9, 8), F(7, 6), F(6, 5), F(11, 9)):
        j = F(3, 2)-c*c
        m = c*(1-j)
        mu = m/j
        lo, hi = 3, 577
        assert lo < mu < hi
        pair = {lo: j*(hi-mu)/(hi-lo), hi: j*(mu-lo)/(hi-lo)}
        assert sum(q*v for q, v in pair.items()) == m
        n2 = sum(q*q*v for q, v in pair.items())
        K = n2+c*m+(j*j-2*j)/2
        assert K > 2*c*c
        assert n2+c*m >= c*m/j >= 3*c
        for L in (F(-4), F(0), F(5, 2)):
            for i in range(5):
                dx, dW, dy, dP, de = (F(i == h) for h in range(5))
                dQ, dj, db = -j*dy, m*dx, -m*dy
                djx, dbx = n2*dx, -n2*dy
                dc = (-dj+L*de)/(2*c)
                dWd = dc*(1-j)-c*(dW+dj)-djx
                dPd = -c*(dP+db)-dbx+dQ*(1-j/2)
                assert dWd == -c*dW-(K+F(1, 2))*dx+(1-j)*L*de/(2*c)
                assert dPd == -c*dP+K*dy
                count += 1
    print("Fixed point linearization columns:", count)


def spectral_margin():
    # At the upper endpoint sqrt(3/2), c*(3-2c)>1/2
    # reduces to 3*sqrt(3/2)>7/2. The expression decreases for c>1.
    assert 9*F(3, 2) > F(7, 2)**2
    for q in (3, 17, 99, 577, 3363):
        def equation(c):
            return c*c+c/(q+c)-F(3, 2)
        left, right = F(1), F(5, 4)
        for _ in range(90):
            mid = (left+right)/2
            if equation(mid) < 0:
                left = mid
            else:
                right = mid
        assert equation(left) < 0 <= equation(right)
        # For a pure mode K=q*c+j*j/2-j.
        jmax = right/(q+right)
        assert q*left-jmax > 2*right**2
        # Enclose p using p*(p+1)=K/c^2, by integer search.
        jmin = left/(q+left)
        low = (q*left+jmax*jmax/2-jmax)/right**2
        high = (q*right+jmin*jmin/2-jmin)/left**2
        a, b, scale = 0, q*10000, 10000
        while b-a > 1:
            z = (a+b)//2
            if z*(z+scale) < low*scale*scale:
                a = z
            else:
                b = z
        assert a*(a+scale) < low*scale*scale < high*scale*scale < b*(b+scale)
        print(f"q={q}: {a}/10000 < p < {b}/10000")


if __name__ == "__main__":
    reduced_jets()
    node_linearization()
    spectral_margin()
