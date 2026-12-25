"""Local algebra checks for smooth.md, including a nondiagonal homogeneous center."""
from sympy import Matrix, eye, diag, symbols, zeros, expand, factorial

def cof(A):
    return A.cofactor_matrix()

def skew(A):
    return [A[i,j]-A[j,i] for i,j in [(0,1),(0,2),(1,2)]]

def sy(A):
    return [A[i,j]+A[j,i] for i in range(3) for j in range(i,3)]

# The changes of velocity contribute to temporal curvature by -[beta] B.
b = Matrix(symbols("b:3"))
a,t,N = symbols("a t N")
s = Matrix(symbols("s:3"))
def cross(v):
    x,y,z = v
    return Matrix([[0,-z,y],[z,0,-x],[-y,x,0]])

for order in (1,2):
    eta = t**order/factorial(order)
    # Both the lapse and shift are transformed at the same spatial point.
    # Displaced-point and spatial-Jacobian terms start one order higher.
    assert ((1+a*eta)*N).diff(t,order).subs(t,0) == a*N
    assert ((1+a*eta)*s+eta*b).diff(t,order).subs(t,0)==a*s+b
    assert (t*eta).diff(t,order).subs(t,0)==0

B = Matrix(3,3,symbols('bfield:9'))
for j in range(3):
    F = -cross(B[:,j])
    assert F.T*b == -cross(b)*B[:,j]
print("Velocity jets and temporal curvature contraction checked.")

# Two positive symmetric matrices that do not commute.
E = Matrix([[2,1,0],[1,2,0],[0,0,12]])
q = diag(4,9,36)
m = 6
X = m*q.inv()*E
P = X*X.T
assert E*q != q*E and X != X.T
assert P.is_positive_definite and E.is_positive_definite and q.is_positive_definite
assert P.det()==m**2 and q.det()==m**4 and E.det()==m**2 and X.det()==m
assert E*E == q*P*q/m**2 and E*cof(X).T==q
D = X.T
assert D.inv().T*X==eye(3)
Ep = D*E/m
assert Ep == E*q.inv()*E and Ep.det()==1 and Ep.is_positive_definite
assert cof(Ep)==D.inv().T*cof(E)/m
assert -cof(D.inv().T*X)==-D*cof(X)/m
print("A nondiagonal center and the normalizing change of frame checked.")

u = symbols('u:18')
Y,Z = X+t*Matrix(3,3,u[:9]), E+t*Matrix(3,3,u[9:])
L = Y.det()
T = Z*cof(Y).T
# Time derivative of E cof X^T along X'=cof E, E'=2 det X cof X.
r = symbols('r')
V = (Y+r*cof(Z)).cofactor_matrix().T.diff(r).subs(r,0)
Tdot = 2*L*cof(Y)*cof(Y).T+Z*V
assert Tdot.subs(t,0)==m**3*(P.inv()+(q.inv()*P.inv()).trace()*q)
C = skew(Y.T*Z)+skew(T)+[Z.det()-L**2]
R = sy(T)+sy(Tdot)
def J(rows):
    return Matrix(rows).diff(t).subs(t,0).jacobian(u)
def rank(rows, metric):
    A = J(rows)
    return diag(A,A).col_join(zeros(len(metric),18).row_join(J(metric))).rank()
assert rank(C,R)==19
assert rank(C+skew(Z),R)==25
print("Homogeneous real rank 19 and symmetric-frame rank 25 verified at this center.")
