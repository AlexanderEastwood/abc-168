"""Independent null-cone integrations and finite readout tests. No packages needed."""
from fractions import Fraction as F
from itertools import product, combinations, permutations
from math import exp, log, sqrt, isclose, fsum

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def field(x):
    # Smooth, flat at both endpoints.
    z = (x-1)*(2-x)
    if z <= 0:
        return 0., 0.
    p = exp(4-1/z)
    return p, p*(3-2*x)/z**2


def trapezoid(values, n):
    result = [0.]
    for a,b in zip(values,values[1:]):
        result.append(result[-1]+(a+b)/(2*n))
    return result


def integral(n):
    r = [1+i/n for i in range(n+1)]
    data = [field(x) for x in r]
    dh = [x*d*d for x,(_,d) in zip(r,data)]
    h = trapezoid(dh,n)
    lam = log(2)/h[-1]
    dm = [lam*x*g*exp(lam*y)/2 for x,g,y in zip(r,dh,h)]
    pm = trapezoid(dm,n)
    weights = [p/x**2 for x,(p,_) in zip(r,data)]
    c = trapezoid([v*w for v,w in zip(pm,weights)],n)[-1]
    l = pm[-1]*trapezoid(weights,n)[-1]
    return lam, c, l


def cone(n,lam,scales):
    # Integrate the original mass, null-radius and transverse wave equations.
    # Coordinates are physical r, r_U=-A/2; the third state is S/epsilon.
    m, A, end = 0., 1., 1.
    coefficients = []
    for a in scales:
        assert a >= end
        A *= (1-2*m/a)/(1-2*m/end)
        y = [m,A,0.]
        step = a/n
        def rhs(r,v):
            m,A,_ = v
            D = 1-2*m/r
            assert D > 0
            p,d = field(r/a)
            return [lam*r*r*D*(d/a)**2/2, 2*m*A/(r*r*D), m*A*p/(r*r*D)]
        def inc(k,f):
            return [v+step*f*t for v,t in zip(y,k)]
        for i in range(n):
            x = a+i*step
            k1 = rhs(x,y)
            k2 = rhs(x+step/2,inc(k1,.5))
            k3 = rhs(x+step/2,inc(k2,.5))
            k4 = rhs(x+step,inc(k3,1))
            y = inc([(a1+2*a2+2*a3+a4)/6 for a1,a2,a3,a4 in zip(k1,k2,k3,k4)],1)
        m,A,out = y
        end = 2*a
        coefficients.append(out)
    D = 1-2*m/end
    return coefficients, A/D, A, D


def decode(c,power):
    residual = sqrt(power)
    bits = []
    for w in reversed(c):
        sign = 1 if residual>=0 else -1
        residual -= sign*w
        bits.append(sign)
    assert abs(residual)<1e-7
    return tuple(reversed(bits))


def verify_echo():
    lam,c,l = integral(65536)
    n,q = 7,4
    r = 2*q**(n-1)
    exact = [c*2**i+l*(2**i-q**(-i))/(2*q-1) for i in range(n)]
    obs,P,A,D = cone(2048,lam,[q**i for i in range(n)])
    assert D>=.25
    assert isclose(P,2**n,rel_tol=1e-8)
    assert max(abs(x/y-1) for x,y in zip(obs,exact))<1e-7
    print("Smooth pulse: direct mass and wave evolution agrees with integral formula to 1e-7")
    print("Seven shells: P = %.5f, D = %.5f" % (P,D))
    # alpha=1, exterior Ric(T,T) evaluated at the outer edge.
    eps2 = 2*lam
    scale = eps2/(r*r*P*A)
    signals = []
    for signs in product((-1,1),repeat=n):
        ric = scale*fsum(x*s for x,s in zip(obs,signs))**2
        assert decode(obs,ric/scale) == tuple(s*signs[-1] for s in signs)
        if signs[-1]>0:
            signals.append(ric)
    signals.sort()
    gap = min(y-x for x,y in zip(signals,signals[1:]))
    g = c+l*(1-q**(1-n))/(q-1)
    assert isclose(gap,4*scale*c*(g+c),rel_tol=1e-6)
    print("All 128 sign lists decoded modulo reversal of every sign")
    print("Smallest Ricci spacing %.4e, fraction of largest reading %.4e" % (gap,gap/signals[-1]))
    # Small-amplitude ratios for the transverse wave and the curvature.
    ratios = []
    for eps in (.004,.002):
        vals,P,A,_ = cone(1024,eps*eps/2,[1,3,10])
        S = eps*sum(vals)
        ratios.append((S,S*S/(20**2*P*A)))
    assert abs(ratios[0][0]/ratios[1][0]-8)<.01
    assert abs(ratios[0][1]/ratios[1][1]-64)<.1
    print("Weak-pulse ratios agree with cubic wave and sixth-order Ricci scaling")


def determinant(a):
    n = len(a)
    return fsum(((-1)**sum(p[i]>p[j] for i,j in combinations(range(n),2))) *
                product_of(a[i][p[i]] for i in range(n)) for p in permutations(range(n)))


def product_of(seq):
    x = 1
    for y in seq:
        x *= y
    return x


def minors():
    # Unsynchronized radii and different strengths. Each column is S/epsilon.
    rows = [cone(1024,t,[1,2.6,8,19])[0] for t in [.03,.07,.14,.21]]
    count = 0
    for k in range(1,5):
        for I,J in product(combinations(range(4),k),repeat=2):
            assert determinant([[rows[i][j] for j in J] for i in I])>0
            count += 1
    assert count==69
    print("All 69 nonempty square minors positive in a 4 by 4 numerical example")


def exact_gaps():
    for t,q in product([2,3,F(5,2)],[4,7]):
        c,l = F(13,37), F(17,23)
        seq = [c]
        for i in range(1,30):
            x = t*seq[-1]+l/F(q**i)
            assert x == c*t**i+l*(t**i-F(1,q**i))/(t*q-1)
            assert x-sum(seq) >= c
            if t==2:
                assert x-sum(seq)==c+l*(1-F(1,q**i))/(q-1)
            seq.append(x)
    print("Exact coefficient recurrences and separation bounds pass up to 30 shells")


if __name__ == '__main__':
    verify_echo()
    minors()
    exact_gaps()
    print('PASS')
