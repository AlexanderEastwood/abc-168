"""Finite Taylor rank test for the unscaled smooth slice symbol on fixed rays."""
from sympy import Matrix, eye, diag, Rational, symbols
from flint import fmpq_mat, fmpq
from ranks import sector, cross, stack

n = symbols('n')
def profile(d, direction, expected):
    E = diag(*d)
    k = n*Matrix(direction)
    def block(sign):
        C, rows = sector(d,sign*k,3)
        def guards(j):
            uv = eye(18)[:,j]
            U,V = uv[:9,:].reshape(3,3),uv[9:,:].reshape(3,3)
            db = -sign*cross(k)*U-eye(3)*U.trace()+U.T
            dq = V-E*db.T
            ds = (dq+dq.T)/2
            dtau = (E.inv()*(db+V*E.inv())).trace()
            dh = (ds-E*(E.inv()*ds).trace()/4)*k
            return stack(k*dtau,dh,Matrix([V[i,j]-V[j,i] for i,j in [(0,1),(0,2),(1,2)]]))
        G = Matrix.hstack(*(guards(j) for j in range(18)))
        return C,stack(*rows),G[:6,:],G[6:,:]
    C,R,G,S = block(1)
    D,T,H,Q = block(-1)
    M = stack(diag(C,D),R.row_join(-T),G.row_join(H),diag(S,Q)).applyfunc(lambda x:x.expand())
    assert M.shape == (50,36)
    assert all(x.as_poly(n).degree()<=4 for x in M)
    def rat(q):
        return fmpq(int(q.p),int(q.q))
    a = [[[rat(x.coeff(n,4-j)) for x in row] for row in M.tolist()] for j in range(5)]
    prev, increments = 0, []
    for r in range(1,9):
        m = fmpq_mat([[v for j in range(r) for v in
                       (a[i-j][u] if 0<=i-j<=4 else [0]*36)]
                      for i in range(r) for u in range(50)])
        rank = m.rank()
        increments.append(rank-prev)
        if rank-prev == 36:
            break
        prev=rank
    assert increments==expected and increments[-1]==36
    print(d, direction, increments, 'sharp ray loss', r-5)

a = Rational(1,2)
profile((a,1,2),(1,0,0),[3,6,10,21,29,34,35,36])
profile((a,1,2),(1,1,0),[3,7,12,24,30,35,36])
profile((a,1,2),(1,2,3),[3,7,12,24,30,35,36])
profile((a,4,a),(0,1,0),[3,6,10,21,26,33,36])
profile((a,4,a),(1,0,0),[3,6,10,21,29,34,35,36])
