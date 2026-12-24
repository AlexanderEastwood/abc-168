"""Covariant first derivatives on a detector wave and a pair of pulses.

All ranks use exact elimination in prime fields. The ceiling 240 is the
dimension after Bianchi, not an estimate from a small singular value.
"""
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_geometry import PLAIN, basis, field, jacobian, projected, rank, zero_jet

if not __debug__:
    raise SystemExit("Use Python without -O.")


def responses(H, Y):
    """Return B(e_a,X_j) for every setting direction a and spacetime leg j."""
    out = []
    for sign, directions, legs in zip((-1,1), basis(), (H,Y)):
        for e in directions:
            out.append([[sign*z for z in projected(e, x)] for x in legs])
    assert len(out) == 36
    return out


def hessians():
    # Six mixed slots and three coupled diagonal slots form a basis for
    # symmetric two-tensors with -h00+h11+h22+h33=0.
    for a,b in list(PLAIN) + [(1,1),(2,2),(3,3)]:
        h = [[0]*4 for _ in range(4)]
        h[a][b] = h[b][a] = 1
        if a == b:
            h[0][0] = 1
        assert h[0][0] == sum(h[i][i] for i in (1,2,3))
        yield h


def gradient_columns(terms):
    for v in terms:
        for h in hessians():
            # G[k,ij] changes by B(h_ki, X_j) - B(h_kj, X_i).
            yield [h[k][i]*v[j][c] - h[k][j]*v[i][c]
                   for k in range(4) for i,j in PLAIN for c in range(12)]


def component(g,k,i,j,c):
    if i == j:
        return 0
    n = PLAIN.index((min(i,j),max(i,j)))
    return (1 if i<j else -1)*g[72*k+12*n+c]


def check_gradient(g):
    assert len(g) == 288
    for i,j,k in combinations(range(4),3):
        for c in range(12):
            assert (component(g,i,j,k,c) + component(g,j,k,i,c)
                    + component(g,k,i,j,c)) == 0


def divergence(g):
    return [sum((-1 if i==0 else 1)*component(g,i,i,j,c) for i in range(4))
            for j in range(4) for c in range(12)]


def main():
    H,Y = zero_jet()
    assert field(H,Y) == [0]*72
    terms = responses(H,Y)
    first = list(jacobian(H,Y))
    cols = list(gradient_columns(terms))
    assert len(cols) == 36*9
    for g in cols:
        check_gradient(g)
    currents = [divergence(g) for g in cols]
    # Independent derivative using the four input legs of the quadratic map.
    for a in range(36):
        for n,h in enumerate(hessians()):
            for k in range(4):
                change = [0]*72
                for i in range(4):
                    if h[k][i]:
                        index = 24*i+a if a<24 else 96+12*i+(a-24)
                        change = [x+y for x,y in zip(change, first[index])]
                assert change == cols[9*a+n][k*72:(k+1)*72]
    for p in (101,1009):
        ranks = rank(first,p), rank(cols,p), rank(currents,p)
        assert ranks == (72,240,48)
        print('Ranks mod',p,'for curvature, first derivative and current:',ranks)
    assert any(currents)
    print('Hessian directions:',len(cols),'Bianchi checks:',len(cols)*4*12)
    print('First derivative dimensions: general', 240, 'in vacuum', 240-48)


def wedge(a,b):
    return [[a[i]*b[j]-a[j]*b[i] for j in range(4)] for i in range(4)]


def add(a,b):
    return [x+y for x,y in zip(a,b)]


def square(f):
    return 2*(f[0][1]*f[2][3]-f[0][2]*f[1][3]+f[0][3]*f[1][2])


def test_pulses():
    # Coordinates t,x,y,z and null variables u=t-z, v=t+z.
    du,dv = (1,0,0,-1),(1,0,0,1)
    dx,dy = (0,1,0,0),(0,0,1,0)
    for k in (du,dv):
        for d in (dx,dy):
            w = wedge(k,d)
            # Bianchi and vacuum divergence for any profile of k.x.
            for i,j,l in permutations(range(4),3):
                assert k[i]*w[j][l]+k[j]*w[l][i]+k[l]*w[i][j] == 0
            for j in range(4):
                assert sum((-1 if i==0 else 1)*k[i]*w[i][j] for i in range(4)) == 0
    incoming1,incoming2 = wedge(du,dx),wedge(dv,dy)
    vacuum = [add(a,b) for a,b in zip(incoming1,incoming2)]
    assert square(incoming1) == square(incoming2) == 0
    assert square(vacuum) == -4
    D = (3,3,-2,-2,-2)
    assert sum(D) == 0 and -sum(x*x for x in D)*square(vacuum) == 120
    # s0 = log 2. Both scalar pulse slopes are 1 in the core.
    fp = -Fraction(1,3)*(2-Fraction(1,2))
    fpp = -Fraction(1,3)*(2+Fraction(1,2))
    ds = add(du,dv)
    dr = [-2*x for x in add(dx,dy)]
    base = wedge(ds,dr)
    actual = [[fp*x for x in row] for row in base]
    assert square(actual) == 0 and actual[0][1:3] == [2,2]
    assert vacuum[0][1:3] == [1,1]
    J = [fpp*sum((-1 if i==0 else 1)*ds[i]*base[i][j]
                 for i in range(4)) for j in range(4)]
    assert J == [0,Fraction(-20,3),Fraction(-20,3),0]
    print('Crossing trace-square coefficients: free sum 120, detector 0')
    print('Crossing current along x and y in units of iD:', J[1], J[2])


if __name__ == '__main__':
    main()
    test_pulses()
    print('PASS')
