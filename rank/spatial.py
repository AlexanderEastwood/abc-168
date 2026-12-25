"""Uniform spatial bound. Verify the endpoint formulas in spatial.md."""
from sympy import symbols, Matrix, eye, I as ii
from multipliers import X, E, B, CB, dXdt, dEdt, cross, jac, entries, zero
from transport import X0, P, Q

r,b = symbols('r b')
omega = Matrix(symbols('o:3'))
w = Matrix(symbols('w:3'))
eta = [Matrix(symbols('p:3')),Matrix(symbols('m:3'))]
def scaled(sign,a):
    U = -(1-r)*X*cross(a)-sign*r*omega*a.T+ii*omega*w.T*X+(1-r)*b*dXdt
    V = -(1-r)*E*cross(a)+ii*(omega.dot(w)*eye(3)-w*omega.T)*E
    V += b*((1-r)*dEdt+sign*r*cross(omega)*CB)
    return U,V
U,V = scaled(1,eta[0])
W,Y = scaled(-1,eta[1])
zero((V-Y).subs(r,1)-2*b*cross(omega)*CB)
zero((V+Y).subs(r,1)-2*ii*(omega.dot(w)*eye(3)-w*omega.T)*E)
for D,a,sgn in [(U,eta[0],1),(W,eta[1],-1)]:
    zero(D.subs(r,1).subs(dict.fromkeys(w,0))+sgn*omega*a.T)
print("High frequency electric difference, sum and connection limits verified.")
dB = -(jac(X0)*entries(U.subs(r,0))).reshape(3,3)
dQ = -V.subs(r,0)*B.T-E*dB.T
L = ii*(2*omega.dot(w)*Q-w*omega.T*Q-Q*omega*w.T)
zero(dQ-L-b*P)
zero(omega.T*L*omega)
assert ((Q.inv()*L).trace()-4*ii*omega.dot(w)).expand()==0
zero(L*omega-ii*(omega.dot(w)*Q*omega-w*(omega.T*Q*omega)[0]))
print("Low frequency metric variation, contraction and trace verified.")
