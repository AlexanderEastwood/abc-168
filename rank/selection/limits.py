"""Exact checks for limits.md. Run with python -I limits.py and SymPy 1.14."""
import sympy as S

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def zero(t):
    v = S.cancel(t)
    assert v == 0, v


def leading(t):
    num, den = S.cancel(t).as_numer_denom()
    assert den.subs(e, 0) != 0
    return min(j for j, in S.Poly(num, e).monoms())


# Gradient of tr(X) det(U)^m by independent differentiation of all six
# coordinates. Work with det(U) first, then the symbolic scalar chain rule.
x, y, z, a, b, c = S.symbols("x y z a b c")
X = S.Matrix([[x, a, b], [a, y, c], [b, c, z]])
I = S.eye(3)
u = X.trace()
U = 3*X/u - I
D = U.det()
adj = U.adjugate()
G = (3*adj - (adj*(I+U)).trace()*I)/u
for row in range(3):
    for col in range(row, 3):
        mult = 1 if row == col else 2
        zero(D.diff(X[row, col]) - mult*G[row, col])
m, w, h, t = S.symbols("m w h t", positive=True)
zero((w*t**m).diff(w) + (w*t**m).diff(t)*h - (t**m + w*m*t**(m-1)*h))
print("Shape determinant gradient and chain rule verified.")

# A nonzero difference of principal symbols for arbitrarily small t > 0.
zero(S.diff(3*(-2*t**3)**m, t, 2) - 9*m*(3*m-1)*(-2*t**3)**m/t**2)
e = S.Symbol("e", real=True)
T = S.diag(1, 1, -2)
P = S.diag(1, -1, 0)
Q = S.Matrix([0, 0, 1]).hat()*P
V = x*P + S.I*y*Q
assert V.det() == 0
assert (V**2-(x**2-y**2)*P**2).expand() == S.zeros(3)
for v, power in ((e*T, 3), (e*P + e**2*T, 4)):
    d, A = v.det(), v.adjugate()
    assert leading(d) == power
    for n in (2, 3, 4):
        gradient = d**n*I + n*d**(n-1)*(3*A-(A*(I+v)).trace()*I)
        assert min(leading(f) for f in gradient if f != 0) == power*(n-1)+2
print("Finite-order estimates attained on algebraic paths for m=2,3,4.")

# The exact polarized data solve the momentum constraint at one instant.
k, eta, Z, delta, q, v = S.symbols("k eta Z delta q v", real=True)
a0 = -1/eta
W = e*q*S.cos(k*Z)
Wt = e*v*S.cos(k*Z)
n = e**2*q*v*S.cos(2*k*Z)/(4*a0)
assert S.trigsimp(a0*n.diff(Z)-Wt*W.diff(Z)) == 0

# A real diagonal coframe with spatial scales l1,l2,l3 depending on time
# and Z has spatial A with imaginary diagonal and real xy,yx components.
# Model these and their Z derivatives as independent reals.
u1,u2,u3,b1,b2 = S.symbols("u1 u2 u3 b1 b2", real=True)
du1,du2,du3,db1,db2 = S.symbols("du1 du2 du3 db1 db2", real=True)
l1,l2,l3 = S.symbols("l1 l2 l3", positive=True)


def spatial(A1,A2,A3,B1,B2):
    return S.Matrix([[S.I*A1,B1,0],[B2,S.I*A2,0],[0,0,S.I*A3]])


A = spatial(u1,u2,u3,b1,b2)
Az = spatial(du1,du2,du3,db1,db2)
B = A.cofactor_matrix()+S.Matrix([0,0,1]).hat()*Az
E = S.diag(l2*l3,l3*l1,l1*l2)
N = E.inv()*B
R = S.diag(-1, 1, 1)
assert (R*N*R-N.conjugate()).expand() == S.zeros(3)
print("Initial momentum and polarized conjugation symmetry verified.")

# At order two in amplitude, tr(U^2) = tr((2h)^2).
alpha = -k*eta + delta
hP = -2*eta**3*S.cos(alpha)*S.cos(k*Z)
hQ = 2*eta**3*S.sin(alpha)*S.sin(k*Z)
H = hP*P+S.I*hQ*Q
J2 = 16*eta**6*(S.cos(2*k*Z)+S.cos(2*alpha))
assert S.trigsimp((4*H**2).trace()-J2, method="fu") == 0
# R(g/s) = s*(R(g) + 3 box log s - 3/2 |grad log s|^2).
mode = 16*eta**6*S.cos(2*k*Z)
box = eta**2*(-mode.diff(eta, 2)+2*mode.diff(eta)/eta+mode.diff(Z, 2))
zero(12*mode + 3*box + (42+12*k**2*eta**2)*mode)
print("The real scale deformation produces a nonconstant scalar curvature at order two.")

# Extra action mixing U with its conjugate.
u, v = S.symbols("u v", real=True)
X_complex = I + (u+S.I*v)*P
J = ((X_complex-I)**2).trace()
delta_f = S.re(X_complex.trace())*S.im(J)**2
zero(delta_f - 48*u**2*v**2)
zero(delta_f.diff(v, 2).subs(v,0) - 96*u**2)
print("The nonholomorphic action has a nonzero second variation off the wave sector.")
