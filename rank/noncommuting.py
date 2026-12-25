"""Exact Fourier rank tests at noncommuting homogeneous centers before normalization."""
from sympy import Matrix, diag, Rational as R, zeros, eye
from sympy.polys.matrices import DomainMatrix
from itertools import combinations


def skew(A):
    return [A[i,j] - A[j,i] for i,j in combinations(range(3),2)]


def cross(k):
    x, y, z = k
    return Matrix([[0,-z,y], [z,0,-x], [-y,x,0]])


def jac(A, B):
    # Bilinear polarization of the cofactor map.
    return (A+B).cofactor_matrix()-A.cofactor_matrix()-B.cofactor_matrix()


def stream(A,B,r):
    return sum((jac(A[i],B[r-i]) for i in range(r+1)), zeros(3))


def signal(X0, E0):
    X,E,B,C = [X0],[E0],[],[]
    for r in range(4):
        B.append(-stream(X,X,r)/2)
        C.append(stream(B,B,r)/2)
        X.append(stream(E,E,r)/(2*(r+1)))
        E.append(stream(X,C,r)/(r+1))
    return X,E,B,C


def column(sig, k, j, wave):
    X,E,B,C = sig
    U, V = [eye(18)[:9,j].reshape(3,3)], [eye(18)[9:,j].reshape(3,3)]
    Y,Z = [],[]
    c = cross(k)
    rows = []
    for r in range(4):
        Y.append(-c*U[r]-stream(X,U,r))
        Z.append(stream(B,Y,r))
        dQ = -sum((V[a]*B[r-a].T+E[a]*Y[r-a].T for a in range(r+1)),zeros(3))
        if not r:
            g = V[0].T*k+sum((X[0][i,:].T.cross(V[0][i,:].T)+
                             U[0][i,:].T.cross(E[0][i,:].T) for i in range(3)),zeros(3,1))
            h = (E[0].cofactor_matrix().T*V[0]+C[0].T*Y[0]).trace()
            rows.append(list(g)+skew(dQ)+[h])
            Q = -E[0]*B[0].T
            inv = E[0].inv()
            dtau = (inv*(Y[0]-V[0]*inv*B[0])).trace()
            dS = (dQ+dQ.T)/2
            # The real projection adds sector values *before* the common divergence.
            harm = (dS-Q*(Q.inv()*dS).trace()/4)*wave
            guards = [dtau]+list(harm)
            frame = skew(V[0])
        rows.append([dQ[i,j]+dQ[j,i] for i in range(3) for j in range(i,3)])
        if r < 3:
            U.append(stream(E,V,r)/(r+1))
            V.append((c*Z[r]+stream(U,C,r)+stream(X,Z,r))/(r+1))
    return rows + [guards,frame]


def check(d, k0, expected):
    E = Matrix([[2,1,0],[1,2,0],[0,0,12]])
    D = diag(*d)
    X = 6*E.inv()*D
    Q = E*D.inv()*E
    assert X.det() == 6 and X.T*E/6 == D and Q*E != E*Q
    assert X != X.T and Q == E*X.cofactor_matrix().T
    k = X*Matrix(k0)
    sig = signal(X, E)
    def sector(v):
        return [Matrix(a).T for a in zip(*(column(sig, v, j, k) for j in range(18)))]
    pos, neg = sector(k),sector(-k)
    def rank(A):
        return DomainMatrix.from_Matrix(A).rank()
    M = diag(pos[0],neg[0])
    ranks = [rank(M)]
    for r in range(1,5):
        M = M.col_join(pos[r].row_join(-neg[r]))
        ranks.append(rank(M))
    M = M.col_join(pos[5].row_join(neg[5]))
    ranks.append(rank(M))
    M = M.col_join(diag(pos[6],neg[6]))
    ranks.append(rank(M))
    assert ranks == expected, ranks
    print("Wave", tuple(k), "in original coordinates, ranks", *ranks)


check((R(1,2),1,2),(6,10,9),[14,20,25,26,26,30,36])
check((R(1,2),1,2),(1,0,0),[14,20,24,25,26,30,36])
check((R(1,2),4,R(1,2)),(0,1,0),[14,20,22,24,26,30,36])
