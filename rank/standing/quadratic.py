"""Exact coefficient check for the quadratic determinant standing wave.

Run python -I quadratic.py with SymPy 1.14. Reconstruct all equations in
normalized variables. No fitted data, ODE solver or external files.
"""
import sympy as S

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

i, Id = S.I, S.eye(3)
P = S.diag(1, -1, 0)
U, Z = P*P, Id - P*P
K = S.Matrix([0, 0, 1]).hat()
Q = K*P
e = S.Symbol("epsilon", real=True)
names = "x y r s u v w d g c".split()
jet = [S.symbols(" ".join(n + "z"*j for n in names), real=True)
       for j in range(4)]
x, y, r, s, u, v, w, d, g, c = jet[0]
dx, dy, dr, ds, du, dv, dw, dd, dg, dc = jet[1]
spatial = {p: q for row, nxt in zip(jet, jet[1:]) for p, q in zip(row, nxt)}


def test(expr):
    for value in expr if isinstance(expr, S.MatrixBase) else [expr]:
        assert S.expand(value) == 0, S.expand(value)


def coeff(expr, n):
    if isinstance(expr, S.MatrixBase):
        return expr.applyfunc(lambda f: S.expand(f).coeff(e, n))
    return S.expand(expr).coeff(e, n)


def cut(expr):
    return coeff(expr, 0) + e*coeff(expr, 1) + e**2*coeff(expr, 2)


def deriv(expr, direction):
    if isinstance(expr, S.MatrixBase):
        return expr.applyfunc(lambda f: deriv(f, direction))
    return sum(expr.diff(p)*direction[p] for p in expr.free_symbols if p != e)


def D(expr):
    return deriv(expr, spatial)


def cross(A, B):
    return cut((A+B).cofactor_matrix() - A.cofactor_matrix() - B.cofactor_matrix())


def inv(A):
    # All matrices inverted here have constant term I.
    test(coeff(A, 0) - Id)
    return cut(Id - (A-Id) + (A-Id)**2)


X = Id + e*(x*P+i*y*Q) + e**2*(u*U+v*Z+i*w*K)
V = Id + e*(r*P+i*s*Q) + e**2*(d*U+g*Z+i*c*K)
M = cut(X.cofactor_matrix() - i*K*D(X))
J = cut(V.cofactor_matrix())
R = cut(M.cofactor_matrix())
Y = cut(V*M.T)
detV = cut(V.det())
test(detV - detV.conjugate())
LX = cut(J - X)
LV = cut(cross(X, R) - i*K*D(R) - 2*V)

# Identify the time derivative of each scalar coefficient and reassemble
# both matrices. This checks closure, all diagonal relations and zeros.
def amplitudes(A):
    first, second = coeff(A, 1), coeff(A, 2)
    return (first[0, 0], first[1, 0]/i, second[0, 0], second[2, 2], second[1, 0]/i)


time = dict(zip((x, y, u, v, w), amplitudes(LX)))
time.update(zip((r, s, d, g, c), amplitudes(LV)))
for value in time.values():
    test(value - S.conjugate(value))
test(deriv(X, time) - LX)
test(deriv(V, time) - LV)
test(time[x] + r+x)
test(time[y] + s+y)
test(time[r] + 2*r+2*x+D(dx)+2*dy)
test(time[s] + 2*s+2*y+D(dy)+2*dx)
# [L,D]=-D. The constraint derivatives need at most first spatial jets.
time.update({spatial[p]: D(time[p]) - spatial[p] for p in jet[0]})
print("Both evolution matrices close in the real coefficient space.")

# First order. T=tP and h=hP P+i hQ Q in the note.
eta = S.Symbol("eta", negative=True)
z = S.Symbol("z", real=True)
k = S.Symbol("k", positive=True)
phase = S.Symbol("delta", real=True)
angle = -k*eta + phase
t = 2*(S.sin(angle)+k*eta*S.cos(angle))*S.cos(k*z)/k**3
hP = -2*eta**3*S.cos(angle)*S.cos(k*z)
hQ = 2*eta**3*S.sin(angle)*S.sin(k*z)


def Dz(f):
    return -eta*f.diff(z)


def Lt(f):
    return -eta*f.diff(eta)


seed = {x: t + Lt(t), y: -Dz(t), r: -t-hP, s: -hQ}
for row in jet[:2]:
    seed.update({spatial[p]: Dz(seed[p]) for p in row[:4]})
for p in jet[0][:4]:
    test(time[p].xreplace(seed) - Lt(seed[p]))
h = hP*P + i*hQ*Q
test(coeff(M, 1).xreplace(seed) - h + t*P)
test(coeff(J, 1).xreplace(seed) - h - t*P)
test((s-y-dx).xreplace(seed))
print("Standing wave, first-order curvature and evolution verified for every temporal phase.")

# Full spatial constraints, expanded before any constraint substitution.
gauss = cut(D(V.row(2)) + i*sum((X.row(j).cross(V.row(j)) for j in range(3)),
                               S.zeros(1, 3)))
F = 2*x**2 - 2*y**2 + 2*x*dy - 2*dx*y - r**2 + s**2 - dx**2 + dy**2
G = dg - 2*w + 2*c + 2*r*y - 2*s*x
Pz = -w + c + du + r*y - s*x + r*dx - s*dy
H = -4*u - 2*v + 2*d + g + 2*dw + F
test(gauss - e**2*S.Matrix([[0, 0, G]]))
test(Y-Y.T-2*i*e**2*Pz*K)
test(cut(detV-M.det()) - e**2*H)
test(Y-Y.conjugate() - 2*i*(e*(s-y-dx)*Q + e**2*Pz*K))
test(deriv(G, time) + 3*G)
test(deriv(Pz, time) + 4*Pz - (G+D(H))/2)
test(deriv(H, time) + 6*H - 2*D(Pz))
print("All spatial equations and their propagation identities verified.")

# Periodic initial data with arbitrary longitudinal mean m.
m = S.Symbol("m", real=True)
g0 = m + (seed[r].subs(z, 0)*seed[x].subs(z, 0)
          + seed[s].subs(z, S.pi/(2*k))*seed[y].subs(z, S.pi/(2*k)))*S.cos(2*k*z)/2
test(S.expand_trig(Dz(g0) - 2*(r*dx-s*dy).xreplace(seed)))
init = {u: 0, v: 0, w: 0, du: 0, dw: 0, dg: 2*(r*dx-s*dy),
        c: s*x-r*y-r*dx+s*dy, d: -(g+F)/2}
for constraint in (G, Pz, H):
    test(constraint.xreplace(init))
print("Periodic zero and second harmonics solve all initial constraints.")

# Arbitrary evolved data satisfying the three spatial constraints plus
# the first-order reality identity. Check the covariant equations directly.
on_shell = {c: w-du-r*y+s*x-r*dx+s*dy, dg: 2*(du+r*dx-s*dy),
            d: (4*u+2*v-g-2*dw-F)/2}


def check_cov(expr):
    test(cut(expr).xreplace(on_shell).subs(s, y+dx))


psi = -cut(inv(V)*M)
psi_inv = -cut(inv(M)*V)
check_cov(psi - psi.T)
check_cov(psi.det()+1)
check_cov((J.T*M + M.T*J)/2 + detV*psi)
check_cov(J.T*M.conjugate() - M.T*J.conjugate())
check_cov(gauss)
check_cov(-M*psi_inv - V)
check_cov(J*psi_inv + R)
# R is the normalized temporal Sigma on every slice. Its spatial
# derivative follows by differentiating the same identity along z.
check_cov(LX + X - J)
for p, q, j in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    # Independent row-wise cyclic formulas for curvature and temporal closure.
    check_cov((M+i*K*D(X)).row(p) - X.row(q).cross(X.row(j)))
    check_cov((LV+2*V+i*K*D(R)).row(p)
              - X.row(q).cross(R.row(j)) + X.row(j).cross(R.row(q)))
print("Covariant algebraic equations, curvature and closure through order two verified.")
