"""Check the two-particle path code and its surviving coherences."""

from cmath import exp, phase
from math import pi, cos, sin, sqrt
from itertools import product
from random import Random

strings = list(product((0, 1), repeat=2))
n_twirl = 0
for a, b in product(strings, repeat=2):
    delta = (a[0]-b[0], a[1]-b[1])
    # Three phases kill every required nonzero harmonic in [-2,2].
    common = sum(exp(2j*pi*i*sum(delta)/3) for i in range(3))/3
    independent = sum(exp(2j*pi*(i*delta[0]+j*delta[1])/3)
                      for i, j in product(range(3), repeat=2))/9
    assert abs(common-int(sum(a) == sum(b))) < 1e-14
    assert abs(independent-int(a == b)) < 1e-14
    if sum(a) == sum(b) and a != b:
        assert sum(abs(i) for i in delta) == 2
    n_twirl += 1
print("PASS", n_twirl, "path coherence comparisons after two phase averages")


def mul(A, B):
    return [[sum(A[i][k]*B[k][j] for k in (0, 1)) for j in (0, 1)]
            for i in (0, 1)]


def dagger(A):
    return [[A[j][i].conjugate() for j in (0, 1)] for i in (0, 1)]


def mean(A, state):
    B = mul(A, state)
    return B[0][0]+B[1][1]


rng = Random(1310)
mixed = [[.5, 0], [0, .5]]
n_pairs = 0
for _ in range(500):
    t = rng.uniform(.5, 1)
    beta, theta = [rng.uniform(-pi, pi) for _ in range(2)]
    x, y, z = [sqrt(1-t*t)*a for a in
               (cos(theta)*cos(beta), cos(theta)*sin(beta), sin(theta))]
    G = [[t+1j*z, y+1j*x], [-y+1j*x, t-1j*z]]
    alpha, phi, psi = [rng.uniform(-pi, pi) for _ in range(3)]
    a, b, d = cos(alpha)*cos(phi), cos(alpha)*sin(phi), sin(alpha)
    dot = x*a+y*b+z*d
    plus = [[(1+d)/2, (a-1j*b)/2], [(a+1j*b)/2, (1-d)/2]]
    minus = [[(1-d)/2, (-a+1j*b)/2], [(-a-1j*b)/2, (1+d)/2]]
    noisy = [[exp(1j*psi)*value for value in row] for row in G]
    for rho, c in product((0, .125, .5, 1), (0, .5, 1)):
        ell = c*rho**2
        for P, Q, want in ((mixed, mixed, t*t), (plus, mixed, t*(t+1j*dot)),
                           (plus, minus, (t+1j*dot)**2)):
            mult = ell*mean(noisy, P)*mean(dagger(noisy), Q)
            assert abs(mult-ell*want) < 1e-14
            n_pairs += 1
    v = t+1j*dot
    assert abs(abs(cos(phase(v*v)/2))-t) <= 1-abs(v)+1e-14
print("PASS", n_pairs, "common-phase cancellation and logical spin multipliers")
