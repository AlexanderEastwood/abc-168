"""Finite identities for the single two-direction pattern in onepattern.md.

Run python -I onepattern.py with SymPy 1.14. No stored rank calculations.
"""
import sympy as sy

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def zero(expr):
    values = list(expr) if isinstance(expr, sy.MatrixBase) else [expr]
    for value in values:
        assert sy.expand(value) == 0, sy.expand(value)


i, eye, O = sy.I, sy.eye(3), sy.zeros(3)
X = sy.symbols("x1:4", real=True)
jset = range(3)
P, Q, M = [], [], []
for j in range(2):
    v, b, c = (eye[:, h % 3] for h in (j, j+1, j+2))
    P.append(b*b.T-c*c.T)
    Q.append(v.hat()*P[-1])
    M.append((b-i*c)*(b-i*c).T)
    zero(M[-1]-P[-1]+i*Q[-1])
    zero(M[-1]*M[-1])


def curl(B):
    return sum((eye[:, j].hat()*B.diff(X[j]) for j in jset), O)


def div(B):
    return sum((B.row(j).diff(X[j]) for j in jset), sy.zeros(1, 3))


S = sum((P[j]*sy.cos(x)+Q[j]*sy.sin(x) for j, x in enumerate(X[:2])), O)
zero(S-S.T)
zero(S.trace())
zero(div(S))
zero(curl(S)+S)
zero(sum((S.diff(x, 2) for x in X), O)+S)
print("Spatial tensor is real, transverse and traceless, with curl and Laplacian eigenvalue -1.")

# Normalization. Use p=-eta, so a conformal time derivative is -d/dp.
p = sy.Symbol("p", positive=True)
a = 1/p
u = (1+p)*sy.sin(p-1)+(1-p)*sy.cos(p-1)
h = p**3*(1-i)*(sy.cos(p-1)-i*sy.sin(p-1))


def dt(F):
    return -F.diff(p)


zero(dt(dt(u))+2*a*dt(u)+u)
zero(u.subs(p, 1))
zero(dt(u).subs(p, 1)+1)
zero(a**2*h - (i*dt(u)-a*dt(u)-u))
print("Temporal wave equation, nodal data and single complex frequency verified.")

# All matrix rows are spatial, columns internal. Check D_A Sigma and
# the curvature directly, before taking the normalized wedge product.
def cross(A, B):
    return sy.Matrix.vstack(*[
        A.row(j).cross(B.row(k)) + B.row(j).cross(A.row(k))
        for j, k in ((1, 2), (2, 0), (0, 1))
    ])


def gauss(A, B):
    return sum((A.row(j).cross(B.row(j)) for j in jset), sy.zeros(1, 3))


A0, A1 = i*a*eye, curl(u*S) + i*(dt(u)+a*u)*S
E0, E1 = a**2*eye, -a**2*u*S
D0, D1 = -i*a**2*eye, -i*a**2*u*S
zero(div(E0)+gauss(A0, E0))
zero(div(E1)+gauss(A0, E1)+gauss(A1, E0))
zero(dt(E0)-cross(A0, D0))
zero(dt(E1)-curl(D1)-cross(A1, D0)-cross(A0, D1))

C0, C1 = dt(A0), dt(A1)
B0, B1 = A0.cofactor_matrix(), curl(A1)+cross(A0, A1)
zero(C0+D0)
zero(B0+E0)
zero(C1 + D1 + D0*h*S)
zero(B1 + E1 + E0*h*S)
zero(i*C0.T*B0/a**4-eye)
H = i*(C0.T*B1 + C1.T*B0)/a**4
V = (H+H.T)/2 - H.trace()*eye/3
zero(V-2*h*S)
zero(C1.T*B0.conjugate() + C0.T*B1.conjugate()
     + B1.T*C0.conjugate() + B0.T*C1.conjugate())
print("Chiral closure, curvature, mixed reality and U variation 2 h S verified.")

# Initial constraint cancellation for q=phi^4 I. First derivatives of
# phi are arbitrary. Test the momentum divergence including both indices.
phi, mean, t = sy.symbols("phi H t", positive=True)
dphi = sy.symbols("phi1:4")
gamma = [[[2*(int(k == j)*dphi[l] + int(k == l)*dphi[j] - int(j == l)*dphi[k])/phi
           for l in jset] for j in jset] for k in jset]
q = phi**4*eye
K = mean*q - t*phi**(-2)*S
for j in jset:
    divergence = 0
    for l in jset:
        divergence += (K[j,l].diff(X[l]) + K[j,l].diff(phi)*dphi[l]
                       - sum(gamma[m][l][j]*K[m,l] + gamma[m][l][l]*K[j,m]
                             for m in jset))/phi**4
    zero(divergence)
zero(K.trace()/phi**4 - 3*mean)
zero((K*K).trace()/phi**8 - 3*mean**2 - t**2*(S*S).trace()/phi**12)
print("Conformal initial momentum, trace and extrinsic curvature norm verified.")

# Temporal principal symbol. In an orthonormal frame the closure map
# takes the coefficient tuple (z,L) to its spatial and temporal parts.
def closure(z, L):
    spatial = sy.Matrix([sum(sy.LeviCivita(a,b,c)*L[b,c]
                             for b in jset for c in jset) for a in jset])
    temporal = z.hat()+i*(eye*L.trace()-L.T)
    return spatial.col_join(temporal.reshape(9, 1))


z = sy.Matrix(sy.symbols("z0:3"))
L = sy.Matrix(3, 3, sy.symbols("l0:9"))
assert closure(z, L).jacobian(list(z)+list(L)).rank() == 12
m = sy.symbols("m0:6")
Y = sy.Matrix([[m[0],m[3],m[4]], [m[3],m[1],m[5]], [m[4],m[5],m[2]]])
L0 = i*(eye*Y.trace()/2 - Y)
zero(closure(sy.zeros(3,1), L0) + sy.zeros(3,1).col_join(Y.reshape(9,1)))
assert (-i*L0/2).reshape(9, 1).jacobian(m).rank() == 6
print("Closure has rank 12 and the temporal symbol on symmetric inputs has rank 6.")

# Spectral coverage by the two standing components.
c, d, v, w = sy.symbols("c d v w", real=True)
Y = S.xreplace({sy.cos(X[0]):c, sy.cos(X[1]):d,
                sy.sin(X[0]):v, sy.sin(X[1]):w})
invariants = sy.Matrix([(Y*Y).trace(), Y.det()]).expand().subs(
    {v**2:1-c**2, w**2:1-d**2}).expand()
zero(invariants[0]-(4-2*c*d))
zero(invariants[1]-(d-c))
zero(invariants.jacobian([c, d]).det()+2*(c+d))
zero(S.det().subs({X[0]:sy.pi/2, X[1]:sy.pi/3})-sy.Rational(1,2))
print("The two-direction invariants, determinant 1/2 and nonzero Jacobian -1 are verified.")

# Explicit order-two check of the scalar constraint including its mean.
phi2 = -sy.cos(X[0])*sy.cos(X[1])/8
mean2 = sy.Rational(1, 3)
zero(-8*sum(phi2.diff(x, 2) for x in X) + 12*mean2 -
     invariants[0].subs({c:sy.cos(X[0]), d:sy.cos(X[1])}))
print("Initial scalar constraint verified at second order with mean H2=1/3.")

# Count occurrences of +d1, -d1, +d2, -d2, respectively.
a1, b1, a2, b2 = sy.symbols("a1 b1 a2 b2", integer=True, nonnegative=True)
n = a1+b1+a2+b2
gap = n**2-(a1-b1)**2-(a2-b2)**2
zero(gap-4*(a1*b1+a2*b2)-2*(a1+b1)*(a2+b2))
print("Squared timelike gap is a sum of nonnegative terms for arbitrary multiplicities.")
