"""Finite algebra checks for recordhorizon.md. No numerical solver."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product


PAIRS = list(combinations(range(4), 2))
SYM = list(combinations_with_replacement(range(4), 2))
G = [-1, 1, 1, 1]


def rank(rows):
    pivots = {}
    for row in rows:
        v = list(map(Q, row))
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in pivots:
                pivots[j] = [x/v[j] for x in v]
                break
            v = [x-v[j]*y for x, y in zip(v, pivots[j])]
    return len(pivots)


def dot(a, b):
    return sum(x*y*g for x, y, g in zip(a, b, G))


def add(a, b, c=1):
    return [x+c*y for x, y in zip(a, b)]


def wedge(a, b):
    return [a[i]*b[j]-a[j]*b[i] for i, j in PAIRS]


def check_screen():
    k = [1, 0, 0, 1]
    l = [Q(1, 2), 0, 0, -Q(1, 2)]
    u, v = add(k, l), add(k, l, 2)
    assert dot(k, l) == -1
    for e in ([0, 1, 0, 0], [0, 0, 1, 0]):
        assert [dot(a, a) for a in (u, add(u, e), v, add(v, e))] == [-2, -1, -4, -3]
        a, b = wedge(u, add(u, e)), wedge(v, add(v, e))
        assert [2*x-y for x, y in zip(a, b)] == wedge(k, e)
    # The generator quaternion has imaginary coefficient F/2.
    # The real part loss for a unit quaternion starts at half its squared magnitude.
    # The dark arm takes half of this loss.
    assert Q(1, 2)**2 * Q(1, 2) * Q(1, 2) == Q(1, 16)
    print("Timelike synthesis of both screen bivectors and coefficient 1/16")


def check_invariance():
    # Null frame (k,l,e1,e2). Boost weights 1,-1,0,0 on tangent vectors.
    weights = [1, -1, 0, 0]
    modes = [(i, j) for i, j in PAIRS if weights[i]+weights[j] == 1]
    assert modes == [(0, 2), (0, 3)]
    # Symmetric quadratic forms on two screen vectors with three color components.
    # Proper internal half turns eliminate color-crossing entries.
    # Cyclic color permutations and a screen quarter turn impose the rest.
    basis = list(combinations_with_replacement(range(6), 2))
    changes = []
    for color in range(3):
        changes.append([(i, 1 if i % 3 == color else -1) for i in range(6)])
    changes.append([(i//3*3+(i+1) % 3, 1) for i in range(6)])
    changes.append([((i+3) % 6, 1 if i < 3 else -1) for i in range(6)])
    rows = []
    for change in changes:
        for index, (a, b) in enumerate(basis):
            i, si = change[a]
            j, sj = change[b]
            row = [0]*len(basis)
            row[index] = 1
            row[basis.index(tuple(sorted((i, j))))] -= si*sj
            rows.append(row)
    assert rank(rows) == len(basis)-1
    assert all(sum(r[i] for i, (a, b) in enumerate(basis) if a == b) == 0
               for r in rows)
    print("Boost weight two and residual rotation tests: one invariant quadratic")


def check_settings():
    # Null vectors (1,n), with n=(e_i+e_j)/sqrt(2) for the last three.
    # Evaluate rationally in Q(sqrt(2)) by using the six axis rows to
    # eliminate time-space terms in those three rows.
    rays = [[1]+[sign*int(i == j) for j in range(3)]
            for i in range(3) for sign in [-1, 1]]
    assert all(dot(k, k) == 0 for k in rays) and rank(rays) == 4
    rows = [[k[i]*k[j]*(1 if i == j else 2) for i, j in SYM] for k in rays]
    for a, b in combinations(range(1, 4), 2):
        entries = {(0, 0): 1, (a, a): Q(1, 2), (b, b): Q(1, 2), (a, b): 1}
        rows.append([entries.get(pair, 0) for pair in SYM])
    assert rank(rows) == 9
    for row in rows:
        assert sum(x*G[i] for x, (i, j) in zip(row, SYM) if i == j) == 0
    print("Horizon directions span dimension 4 and null contractions have rank 9")


def check_stress():
    magnetic = (Q(2), Q(3), Q(4))
    d = [b*b+1/(b*b) for b in magnetic]
    rho = sum(d)/2
    diagonal = [rho]+[rho-x for x in d]
    assert sum(t*g for t, g in zip(diagonal, G)) == 0
    # Differentiate stress in B_i and along six Lorentz generators.
    rows = []
    for axis, b in enumerate(magnetic, 1):
        drho = b-1/b**3
        rows.append([(1-2*int(i == axis))*drho if i == j else 0 for i, j in SYM])
    for a, b in PAIRS:
        L = {(a, b): 1, (b, a): -G[a]*G[b]}
        rows.append([diagonal[j]*L.get((j, i), 0) + diagonal[i]*L.get((i, j), 0)
                     for i, j in SYM])
    assert rank(rows) == 9
    assert all(sum(x*G[i] for x, (i, j) in zip(row, SYM) if i == j) == 0
               for row in rows)
    print("Stress family at fixed X=2I has tangent rank 9")


def check_background():
    count = 0
    for c in product((1, 2, 3), repeat=3):
        for a in product((1, 3), repeat=3):
            w = [Q(x*x, y*y) for x, y in zip(c, a)]
            for u, du in [(Q(1), Q(1)), (Q(3), Q(4, 5)), (Q(1, 3), Q(9, 7))]:
                ddu = -du**2/(2*u)-u**3*sum(w)/2
                rhs = [-(ddu+u**3*(sum(w)-x))/du for x in w]
                rates = [(sum(rhs)-x)/2 for x in rhs]
                h = sum(rates)
                assert h == 2*du/u+ddu/du
                for i in range(3):
                    assert ddu+(h-2*rates[i])*du+u**3*(sum(w)-w[i]) == 0
                count += 1
    print("Anisotropic Yang-Mills equations and constant response:", count)


def check_constraint():
    # Verify propagation even off the constraint locus.
    kappa = Q(6, 17)
    d = [Q(2), Q(5), Q(10)]
    rho = sum(d)/2
    pressure = [rho-x for x in d]
    n = 0
    for rates in product((-2, 0, 1, 3), repeat=3):
        h = sum(rates)
        change = [kappa*p-h*r for p, r in zip(pressure, rates)]
        drho = -sum(r*(rho+p) for r, p in zip(rates, pressure))
        c = (h*h-sum(r*r for r in rates))*Q(1, 2)-kappa*rho
        dc = h*sum(change)-sum(r*v for r, v in zip(rates, change))-kappa*drho
        assert dc == -2*h*c
        if rates == (1, 1, 1):
            assert c == 0
            assert -sum(change)-sum(r*r for r in rates) == kappa*rho
        n += 1
    print("Diagonal constraint propagation:", n)


def check_ratio():
    # Taylor coefficients of b'' = -2 b^3, initial b=b'=1.
    b = [Q(1), Q(1)]
    for n in range(3):
        cubic = sum(b[i]*b[j]*b[n-i-j] for i in range(n+1) for j in range(n-i+1))
        b.append(-2*cubic/((n+1)*(n+2)))
    # Derive H = (b^2 b')'/(4 b^2 b') through order two by power-series division.
    volume = [sum(b[i]*b[j]*(n-i-j+1)*b[n-i-j+1]
                  for i in range(n+1) for j in range(n-i+1))
              for n in range(4)]
    H = []
    for n in range(3):
        H.append(((n+1)*volume[n+1]/4 -
                  sum(H[i]*volume[n-i] for i in range(n)))/volume[0])
    assert H == [0, -4, -6]
    ric, dric = 2*(H[0]**2-H[1]), 2*(2*H[0]*H[1]-2*H[2])
    flux = 2*(b[1]**2+b[0]**4)
    dflux = 2*(4*b[1]*b[2]+4*b[0]**3*b[1])-2*H[0]*flux
    ratio = ric/flux
    slope = (dric-ratio*dflux)/flux
    assert (ratio, slope) == (2, 6)
    print("Constant calibrated coefficient, Ricci/flux value and derivative:", ratio, slope)


if __name__ == "__main__":
    check_screen()
    check_invariance()
    check_settings()
    check_stress()
    check_background()
    check_constraint()
    check_ratio()
