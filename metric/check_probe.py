"""One gauge scalar, three tilts. Exact tests using Python 3.9+."""
from fractions import Fraction as Q
from pathlib import Path
import sys
if not __debug__:
    raise SystemExit('Checks require Python without -O.')
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_characteristics import (settings, gauge, gram, transpose, dot, det,
                                   contraction, add, scale, eliminate)
from check_beam import (ID, T, adj, lin, e, bracket, block, mul, trace, norm2)


def inv(a):
    return eliminate(a, True)


def eye(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def inner(x, a, y):
    return mul(transpose(x), a, y)[0][0]


def col(x):
    return [[val] for val in x]


def zero(a):
    return not any(any(r) for r in a)


def gram_form(l):
    return mul(transpose(l), wi, l)


def coordinates(a):
    return col([Q(dot(v, a), 2100) for v in gauge])


# 84M, 5 exp(xT) and 2100 times the longitudinal derivative.
m = lin((280, e(1,4)), (-140j, e(1,5)), (-280, e(2,3)),
        (-105j, e(5,3)), (300j, e(1,3)))
r = lin((5, ID), (4, T), (2, mul(T,T)))
c = mul(adj(r), m, r)
u = lin((1, c), (-3750j, T), (-1, block(c)))
h = [lin((1, e(4,5)), (1, e(5,4))),
     lin((1j, e(4,5)), (-1j, e(5,4))),
     lin((1, e(4,4)), (-1, e(5,5)))]
assert gram(h) == scale(2,eye(3))
assert all(bracket(t,T) == [[0]*5 for _ in range(5)] and dot(u,t) == 0 for t in h)
assert norm2(u)*32 == 569*2100**2
x, y = contraction(T), contraction(lin((1j,T)))
l0 = contraction(u, 2100)
lh = [contraction(t) for t in h]
v, w = gram(settings), gram(gauge)
vi, wi = inv(v), inv(w)
energy = add(gram_form(x), gram_form(y))
p_op = mul(vi, energy)
p2 = mul(p_op,p_op)
assert mul(p2,p_op) == add(scale(5,p2),scale(-4,p_op))
assert all(zero(mul(l,p_op)) for l in lh)
cx = block(bracket(c,T))
cy = block(lin((1j, bracket(c,T))))
C = lin((1,e(2,1)),(-1,e(1,2)),(1j,e(1,1)),(-1j,e(3,3)),(1,e(3,4)),(-1,e(4,3)))
D = lin((1j,e(2,1)),(1j,e(1,2)),(1j,e(3,4)),(1j,e(4,3)),(1,e(3,5)),(-1,e(5,3)))
assert cx == lin((2100,C)) and cy == lin((2100,D))
comm = bracket(C,D)
assert trace(mul(comm,comm,comm)) == 6j
p = add(mul(transpose(x), wi, coordinates(cx)), mul(transpose(y), wi, coordinates(cy)))
xu = mul(vi,col([Q(dot(t,u),2100) for t in settings]))
assert p == scale(-1,mul(energy,xu))

tilts = [(1,0),(-1,0),(1,1)]
bases = [add(l0,scale(i,x),scale(j,y)) for i,j in tilts]


def formulas(rho):
    r = Q(rho)
    d = (1+r)*(1+4*r)
    first = 6*(8*r+3)/d
    second = [3*(32*r*r+32*r+15)/d**2]*2 + [3*(64*r*r+32*r+13)/d**2]
    a = -14*(1+4*r)/3
    rows = scale(1/(d*(1+4*r)), [[a,-7,32],[a,7,-32],[a,104*r+19,-2*(100*r-23)/3]])
    assert det(rows) == -60088/(9*(1+r)**3*(1+4*r)**4)
    return first, second, rows


def test_coefficients(rho):
    first, second, rows = formulas(rho)
    U = inv(add(v,scale(rho,energy)))
    b = mul(U,p)
    assert all(zero(mul(l,b)) for l in lh)
    assert inner(p,U,p) == first
    for j,l in enumerate(bases):
        t = mul(l,b)
        assert inner(t,wi,t) == second[j]
        t_up = mul(wi,t)
        v0 = mul(transpose(l), t_up)
        changes = [mul(transpose(delta), t_up) for delta in lh]
        # Orthogonal equal lengths remove quadratic dependence on the sphere.
        q = [[inner(a,vi,b) for b in changes] for a in changes]
        assert q == scale(q[0][0], eye(3))
        assert [2*inner(a,vi,v0) for a in changes] == rows[j]
    return U


def response(U, rho, i, direction, z):
    # Direct inversion of the 36-state symbol and separate 12-state formula.
    base = add(l0,y) if i == 3 else bases[i]
    l = add(base,*(scale(c,h) for c,h in zip(direction,lh)))
    A = add(v,scale(rho,energy))
    symbol = add(scale(z,A),scale(-rho,gram_form(l)))
    raw = inner(p,inv(symbol),p)
    t = mul(l,U,p)
    Z = scale(rho,mul(l,U,transpose(l),wi))
    resolvent = inv(add(scale(z,eye(12)),scale(-1,Z)))
    reduced = (inner(p,U,p)+rho*inner(t,mul(wi,resolvent),t))/z
    assert raw == reduced < 0
    return raw


def recover(U, rho, direction):
    first, second, rows = formulas(rho)
    third = []
    for l in bases:
        t = mul(wi,l,U,p)
        def coefficient(matrix):
            s = mul(transpose(matrix),t)
            return inner(s,U,s)
        base = (coefficient(add(l,lh[0]))+coefficient(add(l,scale(-1,lh[0]))))/2
        value = coefficient(add(l,*(scale(a,h) for a,h in zip(direction,lh))))
        third.append(value-base)
    assert mul(inv(rows),col(third)) == col(direction)


def main():
    for rho in map(Q,[1,2,3,4,5]):
        test_coefficients(rho)
    print("Cubic operator identity and direct curvature source verified")
    print("Three tilts x five ratios: leading terms, isotropic quadratic, linear rows pass")
    print("rho=1 response rows:", [[str(v) for v in row] for row in formulas(1)[2]])
    rho = Q(2,3)
    U = test_coefficients(rho)
    direction = [Q(2,3),Q(-1,3),Q(2,3)]
    assert sum(x*x for x in direction) == 1
    recover(U,rho,direction)
    for i,j in [(0,1),(0,2),(0,3),(1,1),(2,1)]:
        response(U,rho,i,direction,-Q(17,j))
    print("Off-grid recovery (2,-1,2)/3 at rho=2/3, five independent 36 vs 12 solves")
    # y-only tilts cannot distinguish the reflected pair.
    ref = [direction[0],-direction[1],-direction[2]]
    assert response(U,rho,3,direction,-7) == response(U,rho,3,ref,-7)
    print("Reflection ambiguity checked on an additional timelike slice")
    print("PASS")


if __name__ == '__main__':
    main()
