"""Check normal.md at noncommuting and repeated-eigenvalue rational examples."""
from sympy import Matrix, diag, symbols, Rational, zeros, I

def cof(X):
    return X.cofactor_matrix()

def skew(Y):
    return Matrix([Y[0,1]-Y[1,0], Y[0,2]-Y[2,0], Y[1,2]-Y[2,1]])

def sym6(w):
    a,b,c,d,e,f = w
    return Matrix([[a,b,c], [b,d,e], [c,e,f]])

def check(E, q):
    assert E.is_positive_definite and q.is_positive_definite
    assert E == E.T and q == q.T
    m = E.det()**Rational(1,2)
    X = m*q.inv()*E
    P = X*X.T
    assert E.det()==m**2 and X.det()==m and P.det()==m**2 and q.det()==m**4
    assert E*E==q*P*q/m**2
    B = -cof(X)
    psi = E.inv()*B
    assert psi == psi.T and psi.det()==-1
    R = q.inv()*P.inv()
    T = R.trace()
    assert psi.trace()==-m**2*T
    N = Rational(5,7)
    dP = 2*N*m**3*q.inv()
    dq = N*m**3*(P.inv()+T*q)
    dm = (P.inv()*dP).trace()*m/2
    assert dm==N*m**4*T and (q.inv()*dq).trace()==4*dm/m
    dR = -q.inv()*dq*R-R*dP*P.inv()
    assert dR == -N*m**3*(3*R*R+T*R)
    c = m**5*(3*(R*R).trace()-T**2)
    assert c>0 and c==m*(3*(psi*psi).trace()-psi.trace()**2)
    assert -2*m*dm*T - m**2*dR.trace()==N*c
    # Tangents of determinant and clock restrictions on the 12 entries.
    u = symbols('u:12')
    U,V = sym6(u[:6]), sym6(u[6:])
    a,b = (P.inv()*U).trace(), (q.inv()*V).trace()
    dT = -(q.inv()*V*R+R*U*P.inv()).trace()
    assert Matrix([b-2*a, -m**2*(a*T+dT)]).jacobian(u).rank()==2
    # Find the rotation preserving symmetry of E.
    x,y,z = w = symbols('x y z')
    H = Matrix([[0,-z,y],[z,0,-x],[-y,x,0]])
    Y = 2*N*m**2*X.inv().T
    W = skew(E*H).jacobian(w)
    assert W.det()!=0
    H = H.subs(dict(zip(w,-W.inv()*skew(Y))))
    dX = N*cof(E)+X*H
    dE = (dq*X+q*dX-dm*E)/m
    assert dX*X.T+X*dX.T==dP
    assert dE==dE.T and dE==Y+E*H
    F0 = I*(dX-X*H)
    assert F0*B.inv()==-I*N*m**2*q.inv()
    assert F0*psi.inv()==-I*N*cof(B)
    assert X.T*E == E.T*X
    assert I*(F0.T*B+B.T*F0)/2 == -N*m**2*psi
    assert F0.T*B+B.T*F0.conjugate()==zeros(3)
    return H

E = Matrix([[2,1,0],[1,2,0],[0,0,12]])
q = diag(4,9,36)
assert E*q!=q*E and check(E,q)!=zeros(3)
print("Noncommuting center: regular clock slice and nonzero frame rotation checked.")
E = diag(2,2,Rational(1,4))
assert check(E,E)==zeros(3)
print("Double eigenvalue: regular clock slice and zero frame rotation checked.")
print("Both cases: determinant, clock speed, evolution, Gauss and wedge identities checked.")
