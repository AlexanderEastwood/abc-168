"""Clock, spatial coordinates, and internal frame at a diagonal event.
Run beside the rank scripts with SymPy and assertions enabled.
"""
from sympy import Matrix, eye, I, diag, symbols, cancel, expand, Rational
from ranks import cross, jac, cof

def zero(Y):
    assert not any(cancel(t) for t in Y)

x = Matrix(symbols("x:3", positive=True))
m = x[0]*x[1]*x[2]
e0,e1 = symbols("a b", positive=True)
e = Matrix([e0,e1,m**2/(e0*e1)])
X, E, B = diag(*x), diag(*e), -diag(*cof(x))
Xdot = diag(*cof(e))
Edot = diag(*(jac(x)[::4,::4]*cof(-cof(x))))
Bdot = -diag(*(jac(x)[::4,::4]*cof(e)))
Q = -E*B.T
psi = E.inv()*B
F0 = I*Xdot
C = diag(*cof(-cof(x)))
zero(F0*psi.inv()+I*C)
zero(F0*B.inv()+I*E.det()*Q.inv())
print("Temporal curvature and two-form signs verified.")
k = Matrix(symbols("k:3", real=True))
v = Matrix(symbols("v:3"))
rot = Matrix(symbols("h:3"))
n = symbols("n")
U = -X*cross(rot)-k*rot.T+I*k*v.T*X+n*Xdot
V = -E*cross(rot)+I*(v.dot(k)*eye(3)-v*k.T)*E+n*(Edot+cross(k)*C)
dB = -cross(k)*U-(jac(x)*U.reshape(9,1)).reshape(3,3)
zero(dB-(-B*cross(rot)+I*(v.dot(k)*eye(3)-v*k.T)*B+n*(Bdot+I*cross(k)*F0)))
dpsi = E.inv()*(dB-V*psi)
psidot = E.inv()*(Bdot-Edot*psi)
zero(dpsi-n*psidot-(cross(rot)*psi-psi*cross(rot)))
p = psi.diagonal()
assert cancel(psidot.trace()-m*sum((p[i]-p[j])**2 for i in range(3) for j in range(i)))==0
print("The trace sees exactly the normal displacement, with strictly positive speed at anisotropy.")
dQ = -(V*B.T+E*dB.T).subs(n,0)
D = I*v*k.T
zero(dQ-2*D.trace()*Q+D*Q+Q*D.T)
dKscaled = dQ-Q*(Q.inv()*dQ).trace()*Rational(1,4)
zero(I*dKscaled*k-k.dot(Q*k)*v)
print("The harmonic-coordinate symbol fixes the nonzero spatial shift.")
J = (-E*cross(rot))
for i in range(3):
    for j in range(i):
        assert expand((J-J.T)[i,j]+(e[i]+e[j])*cross(rot)[i,j])==0
print("The three antisymmetric entries of the electric field fix the internal rotation.")
