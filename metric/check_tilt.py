"""Directional expansion of a Hopf torus. Exact checks on rational angles."""
from fractions import Fraction as F
from itertools import product


if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def mul(*matrices):
    A = matrices[0]
    for B in matrices[1:]:
        A = [[sum(x*y for x, y in zip(row, col)) for col in zip(*B)] for row in A]
    return A


def transpose(A):
    return list(zip(*A))


def diag(x, y):
    return [[x, 0], [0, y]]


def scale(x, A):
    return [[x*t for t in row] for row in A]


def add(A, B):
    return [[x+y for x, y in zip(u, v)] for u, v in zip(A, B)]


def slope(fn, X, V):
    # Exact for a quadratic function along the indicated line.
    return scale(F(1,2), add(fn(add(X,V)),scale(-1,fn(add(X,scale(-1,V))))))


def trace(X):
    return X[0][0]+X[1][1]


def wedge_dot(A, B, C, D):
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    return dot(A,C)*dot(B,D)-dot(A,D)*dot(B,C)


def check(k, sigma, gamma, a, H, eps, c, s):
    r = 1/(a*a)
    rho = sigma*r+gamma*r*r/2
    hx, hy = H+eps, H-eps
    hz = (k*rho-hx*hy)/(2*H)
    assert hx*hy+hy*hz+hz*hx == k*rho
    assert hz-(k*rho-H*H)/(2*H) == eps*eps/(2*H)
    P, dP = diag(r,r),diag(-2*r*hx,-2*r*hy)
    R = [[c,-s],[s,c]]
    B = mul(transpose(R),diag(-1,1),R)
    assert c*c+s*s==1 and trace(B)==0
    C2, S2 = c*c-s*s,2*c*s
    C4, S4 = C2*C2-S2*S2,2*C2*S2

    def flux(X):
        return add(scale(sigma+gamma*trace(X),X),scale(-gamma,mul(X,X)))

    assert trace(mul(flux(P),B))==0
    jerk = trace(mul(slope(flux,P,dP),B))/(sigma+2*gamma*r)
    lam = -4*sigma*r*eps/(sigma+2*gamma*r)
    assert jerk == -lam*C2
    Q3 = scale(-2*jerk,B)
    assert trace(Q3)==0

    # The xy block suffices as the time and z diagonal variations vanish.
    def einstein(Q):
        W = mul(P,Q)
        t = trace(W)
        g2 = t*t-trace(mul(W,W))
        ans = add(scale(sigma+gamma*t,Q),scale(-gamma,mul(Q,P,Q)))
        return scale(k,add(ans,scale(-gamma*g2/4,diag(a*a,a*a))))

    Z = slope(einstein,diag(1,1),Q3)
    assert Z == scale(k*sigma,Q3)
    assert Z[0] == [-k*sigma*lam*(1+C4),k*sigma*lam*S4]

    # Compute each gauge contraction in span(Tx,Ty,N).
    x,y,n = [1,0,0],[0,1,0],[0,0,1]
    L = [jerk*(B[i][0]*wedge_dot(n,y,n,y)+B[i][1]*wedge_dot(x,n,n,y))/2
         for i in range(2)]
    assert L == [lam*(1+C4)/4,-lam*S4/4]
    assert Z[0] == [-4*k*sigma*t for t in L]
    if eps:
        assert (4*L[0]/lam-1)**2+(-4*L[1]/lam)**2 == 1
    else:
        assert L == [0,0]


count = 0
for n,k,eps in product(range(-10,11), (F(1),F(4,5)), (F(0),F(1,11),-F(1,47))):
    t = F(n,7)
    c,s = (1-t*t)/(1+t*t),2*t/(1+t*t)
    check(k,F(3,4),F(7,11),F(5,4),F(2,7),eps,c,s)
    count += 1
print("Constraint, normal response and two independent contractions:",count,"cases")
print("Every nonzero shear gives the same recovered fourth-angle pair in both channels")
print("PASS")
