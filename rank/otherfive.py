"""Exact independent verification of a fifth-order bad direction by polarization."""
from sympy import Matrix, diag, eye, zeros, symbols, cancel, Rational, oo
n=symbols('n', positive=True)
I=eye(3)
D=diag(Rational(1,2),1,2)
k=Matrix([0,n,0])
def co(X):
    return X.cofactor_matrix()
def J(X,Y):
    return (co(X+Y)-co(X)-co(Y)).applyfunc(cancel)
def conv(X,Y,r):
    return sum((J(X[j],Y[r-j]) for j in range(r+1)),zeros(3))
def skew(Q):
    return [Q[i,j]-Q[j,i] for i,j in [(0,1),(0,2),(1,2)]]
def run(sign):
    a=sign/n
    X,E,B,H=[I],[D],[],[]
    U=[Matrix([[120*a**2-170*a**4,0,-48*a-86*a**3-280*a**5],
                [0,-48-36*a**2+355*a**4,0],
                [48*a+226*a**3,0,30*a**2+290*a**4]])]
    V=[Matrix([[115*a**2+260*a**4,0,36*a-128*a**3],
                [0,120*a**2+495*a**4,0],
                [36*a-128*a**3,0,380*a**2+430*a**4]])]
    assert U[0][1,1].limit(n,oo)==-48 and V[0]==V[0].T
    dB,dH,R=[],[],[]
    K=sign*Matrix([[0,0,n],[0,0,0],[-n,0,0]])
    for r in range(4):
        B.append(-conv(X,X,r)/2)
        H.append(conv(B,B,r)/2)
        dB.append(-K*U[r]-conv(X,U,r))
        dH.append(conv(B,dB,r))
        dQ=-sum((V[j]*B[r-j].T+E[j]*dB[r-j].T for j in range(r+1)),zeros(3))
        if r==0:
            G=sign*V[0].T*k+sum((I[i,:].T.cross(V[0][i,:].T)+U[0][i,:].T.cross(D[i,:].T) for i in range(3)),zeros(3,1))
            C=Matrix(list(G)+skew(dQ)+[(co(D)*V[0]+dB[0]).trace()])
            T=(D.inv()*(dB[0]+V[0]*D.inv())).trace()
            dS=(dQ+dQ.T)/2
            guards=(k*T).col_join((dS-D*(D.inv()*dS).trace()/4)*k)
        R.extend((dQ+dQ.T)[i,j] for i in range(3) for j in range(i,3))
        if r<3:
            X.append(conv(E,E,r)/(2*(r+1)))
            E.append(conv(X,H,r)/(r+1))
            U.append(conv(E,V,r)/(r+1))
            V.append((K*dH[r]+conv(U,H,r)+conv(X,dH,r))/(r+1))
    return C,Matrix(R),guards
p,r,g=run(1)
q,s,h=run(-1)
assert (g+h).applyfunc(cancel)==zeros(6,1)
z=Matrix.vstack(p,q,r-s).applyfunc(lambda x:cancel(x*n**5))
assert {j:abs(x) for j,x in enumerate(z) if x}=={1:140,4:140,8:140,11:140,16:280,22:2520,28:9100,34:Rational(96950,3)}
print('Independent polarization at wave (0,n,0) gives the same eight absolute residuals, all decaying as n^-5.')
