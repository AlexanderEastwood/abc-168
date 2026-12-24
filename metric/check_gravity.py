"""Exact tests for gravity.md. Standard library, Python 3.9+ without -O."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_probe import (add, scale, mul, col, trace, transpose, det, inv, eye, inner,
                         zero, coordinates, cx, cy, p, v, vi, wi, w, x, y, energy, p_op,
                         bases, lh, gram_form, settings, T, dot, h, xu)

C,D = coordinates(cx), coordinates(cy)
px = mul(transpose(x), wi, C)
assert inner(C,wi,C) == inner(D,wi,D) == 6 and inner(C,wi,D) == 0
A = [[1,0,0],[0,0,0],[0,0,-1]]
B = [[0,0,1],[0,0,0],[1,0,0]]
J = [[0,0,0],[0,0,1],[0,1,0]]
slopes = [A, J, add(A, scale(-1,B))]


def constraints():
    assert all(zero(mul(g,p_op)) for g in lh)
    assert all(trace(s) == 0 and s == transpose(s) for s in slopes)
    assert all(sum(s[i][j] for i,s in enumerate(slopes)) == 0 for j in range(3))
    # Curl of twice the change of K. Axes E, F, N.
    curl = [[slopes[(i+1)%3][(i+2)%3][j]-slopes[(i+2)%3][(i+1)%3][j]
             for j in range(3)] for i in range(3)]
    assert curl == [[0,1,0],[1,0,0],[0,0,0]]
    print("Constraint slopes: zero trace, zero divergence, nonzero symmetric curl")


def rows(rho):
    r = F(rho)
    f = 1+4*r
    d = (1+r)*f
    M = [[-14/(3*d),-7/(d*f),32/(d*f)],
         [-7*(8*r+5)/(12*d),-7/(8*d),4/d],
         [F(0),13/f,-25/(3*f)]]
    assert det(M) == -7511/(9*(1+r)*f**4)
    return M


def data(rho):
    U = inv(add(v,scale(rho,energy)))
    ell = bases[0]  # L_u,0 + L_x
    t = mul(ell,U,p)
    assert t == mul(ell,U,px)
    for g in lh:
        assert zero(mul(g,U,p)) and zero(mul(g,U,px))
    return U,t,[t,C,D]


def mixed_rows(U,t,outs,ell):
    left = mul(wi,t)
    a = mul(transpose(ell),left)
    da = [mul(transpose(g),left) for g in lh]
    linear = []
    for c in outs:
        right = mul(wi,c)
        b = mul(transpose(ell),right)
        db = [mul(transpose(g),right) for g in lh]
        Q = [[inner(i,vi,j) for j in db] for i in da]
        assert add(Q,transpose(Q)) == scale(2*Q[0][0],eye(3))
        linear.append([inner(i,vi,b)+inner(a,vi,j) for i,j in zip(da,db)])
    return linear


def finite_limit(rho):
    U,t,outs = data(rho)
    assert mixed_rows(U,t,outs,bases[0]) == rows(rho)
    if rho == 1:
        m = inv(rows(rho))
        assert sum(x*x for row in m for x in row) < 25
        assert inner(t,wi,t) == F(237,100)
        assert inner(t,wi,t)*sum(inner(q,wi,q) for q in outs) < 36
        assert F(5*6*2*49*28,512**2) < F(1,3)


def tangent(matrix):
    return mul(vi,col([F(dot(b,matrix)) for b in settings]))


def test_exact_acceleration(rho,s,n):
    r = F(rho)
    s = F(s)
    z = -s*s
    U,t,outs = data(r)
    ell = add(bases[0],*(scale(a,l) for a,l in zip(n,lh)))
    X = add(xu,tangent(T),*(scale(a,tangent(g)) for a,g in zip(n,h)))
    assert zero(mul(ell,X)) and mul(energy,X) == scale(-1,p)
    assert inner(X,v,X) == F(633,32)+2
    # Normal T, spatial E,F,N. The last spatial derivative equals X_T.
    Xn = scale(1/s,X)
    operators = [x,y,scale(1/s,ell)]
    mass = add(v,*(scale(r,gram_form(g)) for g in operators))
    mi = inv(mass)
    symbol = add(scale(z,inv(U)),scale(-r,gram_form(ell)))
    assert symbol == scale(z,mass)
    assert mul(symbol,X) == scale(z,add(mul(v,X),scale(-r,p)))
    si = inv(symbol)
    # Direct normal setting acceleration for each spatial slope. Divide
    # the Ricci derivative by -kappa*sigma and remove the known S:Q term.
    def read(S):
        source = add(*(scale(S[i][j],mul(transpose(a),wi,b,Xn))
                       for i,a in enumerate(operators) for j,b in enumerate(operators)
                       if S[i][j]))
        acceleration = scale(r,mul(mi,source))
        return 2*inner(Xn,v,acceleration)
    e,f,g = map(read,slopes)
    measured = [e,e-g,f]
    drives = [px,scale(1/s,mul(transpose(ell),wi,C)),
              scale(1/s,mul(transpose(ell),wi,D))]
    chis = []
    for actual,drive in zip(measured,drives):
        chis.append((actual-2*r*mul(transpose(X),drive)[0][0]/z)/(2*r*r))
        assert chis[-1] == inner(p,si,drive)
    out = [(chis[0]-inner(p,U,px)/z-r*inner(t,wi,t)/z**2)*z**3/r**2]
    out += [(s*a-inner(t,wi,b)/z)*z**2/r for a,b in zip(chis[1:],outs[1:])]
    # Compare with the independent 12-dimensional finite-s map.
    K = mul(ell,U,transpose(ell),wi)
    resolved = mul(K,inv(add(eye(12),scale(r/s**2,K))))
    assert out == [inner(t,wi,mul(resolved,b)) for b in outs]
    return out


def main():
    constraints()
    for r in range(1,6):
        finite_limit(r)
    print("Five-ratio proof: isotropic quadratics and all three signed rows verified")
    print("Unit coupling ratio: s=512 preconditioned error Lipschitz constant < 1/3")
    for r,s in [(F(2,3),5),(F(1),512)]:
        n = [F(2,3),F(-1,3),F(2,3)]
        pos = test_exact_acceleration(r,s,n)
        neg = test_exact_acceleration(r,s,[-a for a in n])
        assert pos != neg
        if s == 512:
            # The affine decoder approximates the exact secant for antipodes.
            approx = mul(inv(rows(r)),col([x-y for x,y in zip(pos,neg)]))
            assert sum((x[0]-2*a)**2 for x,a in zip(approx,n)) < F(1,10000)
    print("Four exact 36-variable acceleration tests match the finite 12-variable formula")
    print("PASS")


if __name__ == '__main__':
    main()
