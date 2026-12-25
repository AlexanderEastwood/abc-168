"""Algebra behind cone.md. Python 3 with SymPy 1.14, no external inputs."""
from itertools import product

import sympy as s

if not __debug__:
    raise RuntimeError("Use assertions.")


def zero(expr):
    for u in list(expr) if isinstance(expr, s.MatrixBase) else (expr,):
        assert s.expand(u) == 0, s.expand(u)


# The quadratic-gradient terms in the curl of the conformal Hessian cancel.
eta = s.diag(-1, 1, 1, 1)
v = s.Matrix(s.symbols("v0:4"))
upper = eta*v
C = s.Symbol("C")
phase = C*eta/2 + v*v.T/4 - (v.T*upper)[0]*eta/8
for a, b, c in product(range(4), repeat=3):
    contracted = sum(upper[d]*(eta[d,a]*phase[c,b] - eta[d,b]*phase[c,a]
                                - eta[c,a]*phase[d,b] + eta[c,b]*phase[d,a])
                     for d in range(4))
    zero(contracted - C*(v[a]*eta[b,c]-v[b]*eta[a,c]))
t = s.Symbol("eta", negative=True)
for h in (t, 1/t):
    zero(t**2*h.diff(t, 2) + t*h.diff(t) - h)
zero(s.wronskian([t, 1/t], t) + 2/t)
print("Conformal curl cancellation and the two time solutions verified.")

# Differential operators on polynomial coefficients of exp(i*omega*eta).
# The matrix of d/deta+i*(omega-lambda) is triangular. Frequency tests
# below show its diagonal on the wanted term cannot vanish for n>=2.
n = s.Symbol("n", integer=True, positive=True)
i = s.I
z = s.Symbol("z")
points = (-n, -1, 1, n)
zero(s.prod(n-j for j in points[:-1]) - 2*n*(n-1)*(n+1))
print("Frequency gaps at n are 2n, n+1 and n-1.")

# Third-order principal symbol. Rotate the spatial frequency to (0,0,k).
# Rows of L here label the internal one-forms. Solve the 12 closure rows
# for the first derivative response to a traceless symmetric matrix Y.
w, k = s.symbols("w k", real=True)
I = s.eye(3)
p = s.Matrix([0, 0, k])
K = p.hat()
A, B, C, D, E = cols = s.symbols("A B C D E")
Y = s.Matrix([[A,B,C],[B,D,E],[C,E,-A-D]])
a = s.Matrix(3, 1, s.symbols("z0:3"))
L = s.Matrix(3, 3, s.symbols("l0:9"))


def axial(L):
    return s.Matrix([L[1,2]-L[2,1], L[2,0]-L[0,2], L[0,1]-L[1,0]])


cl = axial(L).col_join((a.hat()+i*(L.trace()*I-L.T)).reshape(9, 1))
dr = -(Y*p).col_join((Y*(w*I-i*K)).reshape(9, 1))
out = cl.jacobian(list(a)+list(L)).inv()*dr
a, L = out[:3, :], out[3:, :].reshape(3, 3)
electric, magnetic = w*L-a*p.T, -L*K
# Opposite block and trace of same block of -d alpha.
beta = (-(magnetic-i*electric)/2).expand()
sigma = -((magnetic+i*electric)/2).trace().expand()
zero(sigma)
schouten = (beta+beta.T)/2-(sigma/6+beta.trace()/2)*I
zero(schouten.subs(k, 0)-w**2*Y/2)
# Components of curl with the second index transverse to the spatial
# frequency have no contribution from the gradient of the 0j entry.
minor = s.Matrix([w*schouten[r,c] for r,c in
                  ((0,0),(0,1),(0,2),(1,1),(1,2))]).jacobian(cols)
zero(minor.det() - w**7*(w**2-k**2)**4/32)
print("Curl symbol minor = w^7 (w^2-k^2)^4 / 32 on traceless symmetric inputs.")

# Check the normalized polynomial family and the quadratically visible
# mixed harmonic for the specified two-axis pattern.
x, y, b, c, t = s.symbols("x y b c t")
U = s.diag(x,y,-x-y)
q, d = (U*U).trace(), U.det()
P = t*U + b*t**2*(U**2-q*I/3) + (-q*t**2/2-2*b*t**3*d)*I/3
sigma2 = lambda M: (M.trace()**2 - (M*M).trace())/2
G = P.trace()-sigma2(P)+c*P.det()
for j in range(4):
    zero(G.expand().coeff(t, j) - ((b+c)*d if j == 3 else 0))
# Taylor expansion of sqrt(I+tU) through the cubic term.
root = I+t*U/2-t**2*U**2/8+t**3*U**3/16
f = 6-2*root.trace()**2/3
for j in range(4):
    zero((f-q*t**2/2+3*d*t**3/4).expand().coeff(t,j))
R = s.diag(x,y,z)
zero(sigma2(2*I-R)-3*(2*I-R).det()/2
     - 2*(R.trace()-sigma2(R)+3*R.det()/4))
v1, v2 = s.Matrix([0,1,-i]), s.Matrix([-i,0,1])
M1, M2 = v1*v1.T, v2*v2.T
mix = M1*M2 + M2*M1
zero(mix.trace()+2)
zero(mix.det())
assert mix != mix.trace()*I/3
print("Cubic density coefficient -c, Einstein c=3/4 and nonzero mixed harmonic verified.")
