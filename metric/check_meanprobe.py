"""Numerical checks of the rotation-mean estimates. No external packages."""
from cmath import exp
from math import asin, cos, fsum, pi, sin, sqrt

if not __debug__:
    raise RuntimeError("Run without optimization.")

EPS = 2e-11
K = 2 + 3 / sqrt(2)


def chord(t):
    return 2 * sin(t / 2)


def rms(values):
    return sqrt(fsum(abs(v)**2 for v in values) / len(values))


def fourier():
    # Z(u) = sum z_k exp(i k u). The speed is at most sum |k z_k|.
    # Fold across the real axis into space by mapping y to (3y/5,4|y|/5).
    # Arc lengths are preserved. Chords crossing the crease can shorten.
    curves = [{1: 1}, {1: .91, -1: .09},
              {1: .91, 3: .03j}, {1: .90, 2: -.02, -3: .02j},
              {1: .93, -2: .01j, 5: .01}]
    n = 96
    checks = 0
    for coeff in curves:
        assert sum(abs(k*z) for k, z in coeff.items()) <= 1 + EPS
        main = sum(abs(z)**2 for k, z in coeff.items() if abs(k) == 1)
        tail = sum(abs(k*z)**2 for k, z in coeff.items() if abs(k) >= 2)
        angles = [2*pi*j/n for j in range(n)]
        points = [sum(z * exp(1j*k*u) for k, z in coeff.items()) for u in angles]
        # The unfolded and creased models test two different sources of error.
        for fold in [False, True]:
            for j in range(n//2, -1, -1):
                t = 2*pi*j/n
                c = chord(t)
                pairs = zip(points, points[j:] + points[:j])
                w, b = [], []
                for x, y in pairs:
                    dz = x-y
                    b.append(abs(dz))
                    gap = (abs(x.imag)-abs(y.imag)) if fold else dz.imag
                    w.append(sqrt(dz.real**2 + .36*dz.imag**2 + .64*gap**2))
                predicted = sum((2*sin(k*t/2)*abs(z))**2 for k, z in coeff.items())
                assert abs(rms(b)**2 - predicted) < EPS
                q = c*c - rms(w)**2
                assert q >= -EPS
                assert rms([x-y for x,y in zip(b,w)])**2 <= q + EPS
                if j == n//2:
                    e = max(0, q/4)
                    assert 1-e <= predicted/4 + EPS
                    assert predicted/4 <= main + tail/9 + EPS
                    assert 8*tail/9 <= e + EPS
                    if 3 in coeff and len(coeff) == 2:
                        assert abs(predicted/4 - main - tail/9) < EPS
                assert rms([x-c for x in b]) <= c*(sqrt(e)+2*sqrt(tail)) + EPS
                assert rms([x-c for x in w]) <= sqrt(max(0,q))+2*(K-1)*sqrt(e)+EPS
                checks += 1
    print("Fourier and folded-curve comparisons:", checks, "cases, including the third harmonic.")


def latitude():
    # p(x) = (s*x, sqrt(1-s^2)*asin(x_1)). Latitude is 1-Lipschitz
    # for angular distance. At the poles this model can exceed the chord.
    # For a uniform frame (X,V), the first two entries (X_1,V_1)
    # have polar angle uniform and radius sqrt(1-z^2), z of density 3z^2.
    # Integrate z by Simpson's rule and the starting angle on a regular grid.
    n, steps = 240, 80
    circles = []
    for i in range(1, steps+1):
        z = i/steps
        r = sqrt(1-z*z)
        weight = (1 if i == steps else 2 + 2*(i % 2))*z*z/steps
        lat = [asin(r*cos(2*pi*j/n)) for j in range(n)]
        circles.append((weight/n, lat))
    assert abs(fsum(n*w for w,_ in circles) - 1) < EPS
    # Exact from integrating latitude squared against (3/4)*cos(u)^3 du.
    variance = pi*pi/4 - 20/9
    assert abs(fsum(w*fsum(v*v for v in lat) for w,lat in circles)-variance) < 1e-7
    m = 12
    costs = [chord(pi*i/m) for i in range(m+1)]
    count = 0
    for s in [1, .9999, .75, .25]:
        target = 4*(1-s*s)*(1-variance)
        if s < 1:
            assert 2*s < 2 < sqrt(4*s*s+(1-s*s)*pi*pi)
        gaps, deficits = [], []
        for i,c in enumerate(costs):
            shift = n*i//(2*m)
            mean = second = error = 0
            for w, lat in circles:
                distances = [sqrt((s*c)**2+(1-s*s)*(x-y)**2)
                             for x,y in zip(lat, lat[shift:]+lat[:shift])]
                mean += w*fsum(distances)
                second += w*fsum(x*x for x in distances)
                error += w*fsum((x-c)**2 for x in distances)
            gaps.append(c-mean)
            deficits.append(c*c-second)
            assert gaps[-1] >= -EPS
            assert error <= K*K*target + EPS
            assert error <= (.5 + 2.5/sqrt(2))**2 * c*c*target + EPS
            assert deficits[-1] <= c*c*target/2 + EPS
        assert abs(deficits[-1]-target) < 4e-7
        assert all(x <= y+EPS for x,y in zip(deficits, deficits[1:]))
        # Three vertices on one great circle. In Euclidean target space
        # the common-bit cost of each rotated triangle is its half-perimeter.
        for i in range(1,m+1):
            for j in range(1,m+1):
                sides = (i,j,min(i+j,2*m-i-j))
                a = sum(gaps[k] for k in sides)/2
                h = max(sides)
                u = pi*h/(2*m)
                factor = sin(u)*(sin(u)-u*cos(u))
                assert factor*deficits[-1] <= deficits[h]+EPS
                assert deficits[h] <= 4*costs[h]*a+EPS
                count += 1
    print("Latitude detector:", count, "triangle means by quadrature, including pole excess.")


def caps():
    # Exact integrals of sin(t)^(k-1) on the two relevant unit spheres.
    for j in range(1,513):
        r = pi*j/1024
        probs = {3: (r-sin(r)*cos(r))/pi, 4: (1-cos(r))**2*(2+cos(r))/4}
        for k, prob in probs.items():
            assert prob >= (2/pi)**(k-1)*r**k/(k*pi)
    print("Sphere cap lower bounds: 512 radii in each of dimensions three and four.")


if __name__ == "__main__":
    fourier()
    latitude()
    caps()
