"""Exact local tests for interior.md. Python 3.9+, no external dependencies."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import sys
if not __debug__:
    raise SystemExit('Checks require Python without -O.')
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'geometry'))
from check_beam import (e, J, imag, adj, bracket, block, lin, mul, trace, norm2, ZERO)
from check_geometry import rank
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_characteristics import (gram, gauge, settings, transpose, add, scale,
                                   eliminate, contraction)


def close(gens):
    # A nonzero minor over F_101 certifies the real dimension from below.
    queue = list(gens)
    basis = []
    for x in queue:
        assert block(x) == x and trace(x) == 0
        entries = [a for row in x for z in row for a in (z.real,z.imag)]
        assert all(int(a) == a and abs(a) < 10**7 for a in entries)
        column = list(map(int, entries))
        if rank(basis+[column]) > len(basis):
            basis.append(column)
            queue.extend(bracket(x,t) for t in gens)
    return len(basis)


def holonomy():
    p = [imag(1,3),lin((1,J(1,4)),(1,imag(2,5)),(1,J(1,3))),imag(1,5)]
    assert all(block(x) == ZERO and adj(x) == lin((-1,x)) for x in p)
    a,b,c = [bracket(x,y) for x,y in combinations(p,2)]
    assert b == lin((-1,J(3,5)))
    assert a == lin((1,imag(3,4)),(-2j,e(1,1)),(2j,e(3,3)))
    assert c == lin((1,J(1,2)),(-1,imag(4,5)),(-1,imag(3,5)))
    assert close([a,b,c]) == 12
    print("One spatial patch: three curvature matrices generate rank 12 modulo 101")


def pairing(x,y):
    z = trace(mul(adj(x),y)).real
    assert int(z) == z
    return int(z)


def color(x,y):
    return lin((-1,block(bracket(x,y))))


def center():
    def symmetric(i,j):
        return lin((1,e(i,j)),(1,e(j,i)))
    H = lin((1,e(5,5)),(-1,e(3,3)))  # sqrt(2) J_0
    X = [symmetric(3,4),symmetric(1,3),symmetric(1,4)]
    assert all(adj(x) == x and norm2(x) == 2 for x in X+[H])
    assert color(H,X[0]) == J(3,4)
    assert color(X[1],X[2]) == lin((-1,J(3,4)))
    def matter(sign):
        U = [lin((sign,H))]+X
        eta = [-1,1,1,1]
        ids = range(4)
        Q = [[pairing(a,b) for b in U] for a in U]
        G = [[color(a,b) for b in U] for a in U]
        assert all(G[i][j] == ZERO for i,j in product(ids,repeat=2)
                   if {i,j} not in [{0,1},{2,3}])
        F2 = sum(eta[i]*eta[j]*pairing(G[i][j],G[i][j]) for i,j in product(ids,repeat=2))
        T = [[sum(eta[k]*pairing(G[i][k],G[j][k]) for k in ids)
               -F(eta[i]*(i==j)*F2,4) for j in ids] for i in ids]
        assert Q[0][1:] == T[0][1:] == [0,0,0]
        density = 2*trace(mul(G[0][1],G[2][3]))
        assert density == 4*sign
        return Q,T
    assert matter(1) == matter(-1)
    # At the center p^2 is fixed by the desired matter energy.
    for length in [10,100,1000]:
        for eps in [F(1,2),F(1,16)]:
            r = F(5*length,2)
            ell = F(1,10*length)
            rho = (1-eps**2)/r**2  # kappa=sigma=gamma=1
            space = 3*ell**2+ell**4
            v2 = 2*(rho-space)/(1+ell**2)
            assert 0 < space < rho/2 and 0 < 2*v2 < 1
            assert space+(1+ell**2)*v2/2 == rho
            assert v2*length**2 >= F(1,10)
    print("Sign reversal: same scalar and gauge stresses, opposite trace-square signs")
    print("Six scaled examples: energy filled exactly, positive observer margin")


def bend():
    # Use H=sqrt(2) J_0 for rational arithmetic, so signed rate w and
    # bending b below correspond to sqrt(2) times those values in the text.
    H = lin((1,e(5,5)),(-1,e(3,3)))
    X = [lin((1,e(i,j)),(1,e(j,i))) for i,j in [(3,4),(1,3),(1,4)]]
    v = gram(settings)
    wi = eliminate(gram(gauge),True)
    def flat(x, basis):
        return [[F(pairing(a,x))] for a in basis]
    for w,b,rho in [(1,2,F(1)),(-2,1,F(2,3)),(2,-3,F(5,7))]:
        V = lin((w,H))
        Y = [[lin((b if i==j==1 else 0,H)) for j in range(3)] for i in range(3)]
        DV = [lin((i+1,H),(-w*b if i==1 else 0,t)) for i,t in enumerate(X)]
        E = [color(V,x) for x in X]
        B = [[color(x,y) for y in X] for x in X]
        def de(i,j):
            return lin((1,color(DV[i],X[j])),(1,color(V,Y[i][j])))
        def db(i,j,k):
            return lin((1,color(Y[i][j],X[k])),(1,color(X[j],Y[i][k])))
        for i,j in product(range(3),repeat=2):
            momentum = pairing(DV[i],X[j])+pairing(V,Y[i][j])
            momentum += rho*sum(pairing(de(i,k),B[j][k])+pairing(E[k],db(i,j,k))
                                for k in range(3))
            assert momentum == 0
        def pull(a,b):
            return mul(transpose(contraction(a)),wi,flat(b,gauge))
        mass = add(v,*(scale(rho,mul(transpose(contraction(x)),wi,contraction(x)))
                       for x in X))
        rhs = scale(b,flat(H,settings))
        for i in range(3):
            rhs = add(rhs,scale(rho,pull(V,de(i,i))),
                      scale(-rho,pull(X[i],color(V,DV[i]))))
            for j in range(3):
                rhs = add(rhs,scale(rho,pull(X[i],db(j,j,i))))
        accel = mul(eliminate(mass,True),rhs)
        normal = mul(transpose(flat(V,settings)),accel)[0][0]
        spatial = sum(pairing(x,d) for x,d in zip(X,DV))
        assert normal == 2*w*b and spatial == -2*w*b
    print("Three full 36-variable acceleration solves and all nine momentum derivatives pass")


def neck():
    for eps in [F(1,2),F(1,8),F(1,64)]:
        L = 100
        for r in [2*L,F(5*L,2),3*L]:
            m = (1-eps**2)*r/2
            dm = (1-eps**2)/2
            assert 1-2*m/r == eps**2
            # Proper distance derivative of r, and its next derivative.
            dr2, ddr = 1-2*m/r,-dm/r+m/r**2
            scalar = -4*ddr/r+2*(1-dr2)/r**2
            assert scalar == 4*dm/r**2
            assert eps/r > 0
        volume_over_4pi = F(19*L**3,3)/eps
        energy_over_4pi = (1-eps**2)*L/eps
        assert volume_over_4pi*eps == F(19*L**3,3)
        assert energy_over_4pi*eps >= F(3*L,4)
    print("Neck: scalar curvature, proper volume, positive mean curvature and energy pass")


if __name__ == '__main__':
    holonomy()
    center()
    bend()
    neck()
    print("PASS")
