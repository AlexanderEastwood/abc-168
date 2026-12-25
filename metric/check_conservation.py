"""Detector energy examples. Gaussian integers, with normalization factors cleared."""
from itertools import product
from fractions import Fraction


def overlap(x, y):
    return (sum(a*c + b*d for (a,b), (c,d) in zip(x, y)),
            sum(a*d - b*c for (a,b), (c,d) in zip(x, y)))


def norm(x):
    return overlap(x, x)[0]


def combine(j, x, k, y):
    return [(j*a+k*c, j*b+k*d) for (a,b), (c,d) in zip(x, y)]


def feasible(simple, other):
    return any(abs(sum(s*w for s,w in zip(signs,simple))) <= other
               for signs in product((-1,1), repeat=len(simple)))


def check(name, energies, b, c, commuting):
    assert len(b) == len(c) == len(energies)
    assert norm(b) == norm(c) > 0 and overlap(b, c) == (0,0)
    simple, other = [], 0
    for e in sorted(set(energies)):
        def component(v):
            return [z for k,z in zip(energies,v) if k == e]
        x, y = component(b), component(c)
        if len(x) == 1:
            simple.append(norm(x))
        else:
            other += norm(x)
        assert norm(x) == norm(y) and overlap(x, y)[0] == 0
        # The block Gram matrix is invariant under K:(x,y) -> (y,-x).
        assert overlap(y, [(-a,-u) for a,u in x]) == overlap(x, y)
        if commuting:
            assert overlap(x, y) == (0,0)
            assert overlap(combine(1,x,-1,y), combine(1,x,1,y)) == (0,0)
    assert feasible(simple, other) and (sum(simple) == 0) == commuting
    # Equal branch dimensions, theta = pi/4. Omit common normalizations.
    for sign in (-1,1):
        correct = combine(1,b,sign,c)
        wrong = combine(1,b,-sign,c)
        assert overlap(correct, wrong) == (0,0)
        for j,k,err in [(1,1,Fraction(0)), (4,3,Fraction(1,50))]:
            endpoint = combine(j,b,k*sign,c)
            # Endpoint lies in span(a_0,a_1), even for degenerate readouts.
            assert combine(j+k,correct,j-k,wrong) == combine(2,endpoint,0,b)
            a,d = overlap(wrong, endpoint)
            assert Fraction(a*a+d*d, norm(wrong)*norm(endpoint)) == err
            assert norm(endpoint) == (j*j+k*k)*norm(b)
    print(name, 'commuting readout available', commuting, 'errors 0 and 1/50')


check('Balanced qubit', [0,1], [(1,0),(1,0)], [(0,1),(0,-1)], False)
check('Two degenerate energies', [0,0,1,1],
      [(1,0),(0,0),(2,0),(0,0)], [(0,0),(1,0),(0,0),(2,0)], True)
check('Three simple and one degenerate', [0,1,2,3,3],
      [(5,0)]*3+[(5,0),(10,0)], [(0,5)]*3+[(-8,-3),(4,-6)], False)
check('One excitation in two qubits', [0,1,1,2],
      [(0,0),(1,0),(0,0),(0,0)], [(0,0),(0,0),(1,0),(0,0)], True)
for a,b in product(range(21),repeat=2):
    assert feasible([a,b],0) == (a == b)
    for w in range(21):
        assert feasible([a,b],w) == (abs(a-b) <= w)
assert not feasible([1,1,1],0)
assert feasible([2,3,5],0)
print('Signed weight criterion checked on 21 cubed integer triples and two simple spectra')
