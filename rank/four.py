"""Check degree bounds and the diagonal reduction for two noncommuting centers."""
from sympy import Matrix, diag, eye, zeros, Rational as R

D = 2*36*(28+14+4)
T = 2*36*4
N = T*(D+2+4*(D-1))*D**4
assert N == 573801499005806444544 and N % 2 == 0
print("Four-variable bound", N, "with input order", N+10)


def cross(v):
    a, b, c = v
    return Matrix([[0, -c, b], [c, 0, -a], [-b, a, 0]])


def cof(X):
    return X.cofactor_matrix()


def jac(X, U):
    return cof(X+U) - cof(X) - cof(U)


def skew(V):
    return Matrix([V[i, j]-V[j, i] for i, j in [(1, 2), (2, 0), (0, 1)]])


def J(X, E, k, theta):
    return (-X*cross(theta) - k*theta.T, -E*cross(theta))


def SJ(X, E, k):
    cols = [skew(J(X,E,k,eye(3)[:,i])[1]) for i in range(3)]
    return Matrix.hstack(*cols)


def rows(X, E, k, u, v):
    B = -cof(X)
    q = -E*B.T
    db = -cross(k)*u-jac(X,u)
    dq = -v*B.T-E*db.T
    psi = E.inv()*B
    clock = k*(E.inv()*(db-v*psi)).trace()
    # One sector contribution before summing into real or imaginary parts.
    ds = (dq + dq.T)/2
    dK = (ds-q*(q.inv()*ds).trace()/4)/X.det()
    harmonic = dK*k
    H = (cof(E).T*v+cof(B).T*db).trace()
    G = v.T*k
    for i in range(3):
        G += X[i,:].T.cross(v[i,:].T) + u[i,:].T.cross(E[i,:].T)
    return db, dq, clock, harmonic, H, G


m = 6
E = Matrix([[2,1,0],[1,2,0],[0,0,12]])
I = eye(3)
u = Matrix([[1,-5,3],[0,2,-1],[3,3,0]])
v = Matrix([[0,-2,7],[5,7,3],[4,0,-1]])

for d in [diag(2,3,R(1,6)), diag(2,R(1,4),2)]:
    A = m*d*E.inv()
    X = A.T
    assert E.det() == m*m and X.det() == m
    assert X.T*E == E*X and X != X.T
    assert E*d != d*E and A*E/m == d and A.inv().T*X == I
    for k in [Matrix([1,-2,3]), Matrix([-1,2,-3]),Matrix([0,0,5])]:
        kp = A.inv().T*k
        up, vp = A.inv().T*u, A*v/m
        db, dq, c, h, H, G = rows(X,E,k,u,v)
        rp = rows(I,d,kp,up,vp)
        assert rp == (A*db/m,A*dq*A.T/m**2,A.inv().T*c,A*h/m,H/m**2,G/m)

        xi = SJ(I,d,kp).inv()*skew(vp)
        ju,jv = J(I,d,kp,xi)
        un, vn = up-ju, vp-jv
        assert skew(vn) == zeros(3,1)
        assert rows(I,d,kp,un,vn)[1:] == rp[1:]
        ub, vb = A.T*un, m*A.inv()*vn
        eta = SJ(X,E,k).inv()*(skew(v)-skew(vb))
        assert eta == xi
        a,b = J(X,E,k,eta)
        assert (ub+a,vb+b) == (u,v)
    print("Passed noncommuting frame and gauge restoration", list(d.diagonal()))
