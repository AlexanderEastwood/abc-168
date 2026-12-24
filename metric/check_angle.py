"""Exact angle readout in a translated frame on the Hopf torus."""
from fractions import Fraction as F
from itertools import product


if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def unit(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def multiply(*matrices):
    A = matrices[0]
    for B in matrices[1:]:
        A = [[sum(x*y for x,y in zip(u,v)) for v in zip(*B)] for u in A]
    return A


def transpose(A):
    return list(zip(*A))


counter = 0
for i,j,v in product(range(-16,17),range(1,8),(F(-1,7),F(0),F(3,2))):
    c,s = unit(F(i,9))
    a,b = unit(F(j,9))
    R = [[c,-s],[s,c]]
    # Components along the ordered orthogonal bivectors N^T2 and T1^N.
    # A factor sqrt(2) from each derivative cancels the half Gram factor.
    derivative = [[-2*a*b*b,0],[0,2*a*b*a]]
    electric = [[0,v*a],[-v*b,0]]
    M = multiply(transpose(R),derivative,transpose(electric),R)
    observed = M[0][0]-M[1][1], M[0][1]+M[1][0]
    assert observed == (2*a*b*v*2*c*s,2*a*b*v*(c*c-s*s))
    assert sum(u*u for u in observed) == (2*a*b*v)**2
    gram = multiply(transpose(R),electric,transpose(electric),R)
    local = gram[0][0]-gram[1][1], -2*gram[0][1]
    amp = v*v*(a*a-b*b)
    assert local == (amp*(c*c-s*s),amp*2*c*s)
    counter += 1
print("One-block directional identities checked:",counter)
print("PASS")
