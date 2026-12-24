"""Algebraic checks for one-observer shear recovery in moving coordinates."""
from fractions import Fraction as F
from itertools import product


if not __debug__:
    raise SystemExit("Use Python without -O.")


def add(A,B):
    return [[x+y for x,y in zip(u,v)] for u,v in zip(A,B)]


def scale(c,A):
    return [[c*x for x in row] for row in A]


def trans(A):
    return list(zip(*A))


def mul(A,*args):
    for B in args:
        A = [[sum(x*y for x,y in zip(u,v)) for v in trans(B)] for u in A]
    return A


def inv(A):
    (a,b),(c,d) = A
    return scale(F(1)/(a*d-b*c), [[d,-b],[-c,a]])


def cong(A,B):
    return mul(trans(B),A,B)


def solve(C,R):
    # The symmetric solution L of (LC + CL)/2 = R.
    (a,b),(b0,c) = C
    (u,v),(v0,w) = R
    assert b == b0 and v == v0
    y = (2*v-b*(u/a+w/c))/(a+c-b*b*(F(1)/a+F(1)/c))
    return [[(u-b*y)/a,y],[y,(w-b*y)/c]]


I = [[1,0],[0,1]]
D = [[1,0],[0,-1]]
half = F(1,2)
count = 0
for a, ai, ell2, speed, e in product(
        (F(2),F(3),F(5)),(F(1), F(3,2)),(F(2),F(4,5)),
        (F(6,7),F(4)),(F(3,11),F(-1,5))):
    Fm = scale(1/a,I)
    hd = scale(speed*ai*a*e,D)
    L = cong(hd,Fm)
    C = scale(ell2,cong(I,Fm))
    Cd = scale(-half,add(mul(L,C),mul(C,L)))
    obs = (Cd[1][1]-Cd[0][0])/2
    assert obs == speed*ell2*ai*e/a**3
    count += 1
print("PASS", count, "direct shear coefficient checks")

count = 0
for A, x, y, z, t in product(
        ([[1,0],[0,1]], [[2,1],[0,2]], [[-1,2],[1,1]], [[1,0],[-1,3]]),
        (F(-1,3),F(0),F(4,5)),(F(-1), F(1,7)),(F(1),F(-3,2)),
        (F(-2,5), F(0), F(1,2), F(1))):
    Fm = scale(F(1,3),A)
    h = cong(I,inv(Fm))
    assert cong(h,Fm) == I
    hd = [[x,y],[y,z]]
    L = cong(hd,Fm)
    Fd = scale(-half,mul(inv(h),hd,Fm))
    assert Fd == scale(-half,mul(Fm,L))
    ell2 = F(7,3)
    c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    R = [[c,-s],[s,c]]
    Dtheta = cong(D,R)
    P = add(I,scale(x,Dtheta))
    Pd = scale(y,Dtheta)
    C = scale(ell2,cong(P,Fm))
    Cd = scale(ell2,add(add(mul(trans(Fd),P,Fm),cong(Pd,Fm)),mul(trans(Fm),P,Fd)))
    recovered = solve(C,add(scale(ell2,cong(Pd,Fm)),scale(-1,Cd)))
    assert recovered == L
    assert cong(recovered,inv(Fm)) == hd
    count += 1
print("PASS", count, "angular derivative inversions in changing frames")

# Finite triangular inversion with arbitrary two-component shear signals.
count = 0
for n in (2,4,8,16,32):
    xs = [[[F(j+1, n)], [F((-1)**j, n)]] for j in range(n)]
    known = []
    for j,x in enumerate(xs):
        T = [[1,F(j, n)],[F(j+1, n),2]]
        B = [[1, F(1,3)], [F(1,5), 1]]
        measured = mul(T,x)
        for old in xs[:j]:
            measured = add(measured,scale(F(1,n),mul(B,old)))
        for old in known:
            measured = add(measured,scale(F(-1,n),mul(B,old)))
        known.append(mul(inv(T),measured))
        count += 1
    assert known == xs
print("PASS", count, "finite triangular reconstruction steps")

# The angular trace source loses the base gradient exactly. A moving
# observer recovers the two remaining trace-free components.
def tr(X):
    return X[0][0]+X[1][1]


def det(X):
    return X[0][0]*X[1][1]-X[1][0]*X[0][1]


count = 0
for r, z, m, X, Y, c in product(
        (F(0),F(1,3),F(-1,4)), (F(-2,3),F(1,2)),
        (F(-2),F(0),F(9,4)), (F(3),F(-5,6)), (F(3,2),F(0)),
        (F(1,3),F(-2))):
    Fm = [[F(1),r],[F(2)*r,F(1)]]
    h = cong(I,inv(Fm))
    hi = inv(h)
    P = [[1+z,F(1,6)],[F(1,6),1-z]]
    strain = mul(hi,P)
    p = tr(strain)
    sigma, gamma = F(4,3), F(7,5)
    src = add(scale(sigma+gamma*(p+m),strain),
              scale(-gamma,mul(strain,strain)))
    src = add(src,scale(-gamma*(det(strain)+p*m)/2,I))
    assert tr(src) == sigma*p+gamma*det(strain)
    hu = [[2*r,X],[X,1-z]]
    hv = [[1+c,m],[m,r]]
    U, V = mul(hi,hu),mul(hi,hv)
    rhs = scale(-F(1,4),add(scale(tr(U),V),scale(tr(V),U)))
    rhs = add(rhs,scale(half,add(mul(U,V),mul(V,U))))
    assert tr(rhs)-tr(mul(U,V)) == -tr(U)*tr(V)/2
    # W=(X,Y) in an orthonormal angular frame. Read trace and two
    # components of h_v(W,.), reconstruct both independent coefficients.
    Z = cong(hv,Fm)
    tau = tr(V)
    b = Z[0][0]*X+Z[0][1]*Y-tau*X/2
    d = Z[0][1]*X+Z[1][1]*Y-tau*Y/2
    a = (X*b-Y*d)/(X*X+Y*Y)
    q = (Y*b+X*d)/(X*X+Y*Y)
    assert Z == [[tau/2+a,q],[q,tau/2-a]]
    count += 1
print("PASS", count, "angular trace and moving-observer inversions")
