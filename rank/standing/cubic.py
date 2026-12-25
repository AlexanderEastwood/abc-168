"""Independent pointwise cubic compatibility test for the aligned wave.

Run python -I cubic.py with SymPy 1.14. Uses no external data or code.
Operators L and D satisfy [L,D]=-D. All amplitude coefficients are real.
"""
import sympy as S

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

i, Id = S.I, S.eye(3)
K = S.Matrix([0, 0, 1]).hat()
P = S.diag(1, -1, 0)
Q, U, Z = K*P, P*P, Id-P*P
e = S.Symbol("e", real=True)
names = "x y r s u v w d g c x3 y3 r3 s3".split()
jets = [S.symbols(" ".join(n+"z"*j for n in names), real=True)
        for j in range(5)]
spatial = {p:q for a, b in zip(jets, jets[1:]) for p, q in zip(a, b)}
x, y, r, s, u, v, w, d, g, c, x3, y3, r3, s3 = jets[0]


def test(expr):
    for t in expr if isinstance(expr, S.MatrixBase) else [expr]:
        assert S.expand(t) == 0, S.expand(t)


def coeff(expr, j):
    if isinstance(expr, S.MatrixBase):
        return expr.applyfunc(lambda t: S.expand(t).coeff(e, j))
    return S.expand(expr).coeff(e, j)


def cut(A):
    return sum((coeff(A, j)*e**j for j in range(4)), S.zeros(3))


def deriv(expr, direction):
    if isinstance(expr, S.MatrixBase):
        return expr.applyfunc(lambda t: deriv(t, direction))
    return S.expand(sum((expr.diff(p)*direction[p] for p in expr.free_symbols
                         if p != e), S.S.Zero))


def D(expr):
    return deriv(expr, spatial)


def L(expr):
    return deriv(expr, evolution)


X = Id + e*(x*P+i*y*Q) + e**2*(u*U+v*Z+i*w*K) + e**3*(x3*P+i*y3*Q)
V = Id + e*(r*P+i*s*Q) + e**2*(d*U+g*Z+i*c*K) + e**3*(r3*P+i*s3*Q)
M = cut(X.cofactor_matrix()-i*K*D(X))
R = cut(M.cofactor_matrix())
Y = cut(V*M.T)
LX = cut(V.cofactor_matrix()-X)
LV = cut((X+R).cofactor_matrix()-X.cofactor_matrix()-R.cofactor_matrix()
         - i*K*D(R) - 2*V)


def entries(A):
    a, b, h = (coeff(A, j) for j in (1, 2, 3))
    return (a[0, 0], a[1, 0]/i, b[0, 0], b[2, 2], b[1, 0]/i,
            h[0, 0], h[1, 0]/i)


evolution = dict(zip((x, y, u, v, w, x3, y3), entries(LX)))
evolution.update(zip((r, s, d, g, c, r3, s3), entries(LV)))
test(L(X) - LX)
test(L(V) - LV)
for val in evolution.values():
    test(val - S.conjugate(val))
for row in jets[:2]:
    for p in row:
        evolution[spatial[p]] = D(evolution[p]) - spatial[p]

# No conditions on the cubic fields. Compute the full wave operator first.
H3 = coeff(Y[0, 1], 3)/i
test(H3 - S.conjugate(H3))
W = S.expand(L(L(H3)) + 3*L(H3) - D(D(H3)))
assert W.free_symbols.isdisjoint({p for row in jets for p in row[-4:]})
print("Cubic coefficients cancel identically from the wave operator.")

# Solve the spatial constraints at second order and the first-order
# reality equation and its L derivative. Only spatial prolongations follow.
G = D(V[2, 2]) + i*sum(X.row(j).cross(V.row(j))[2] for j in range(3))
spatial_eq = [coeff(f, 2) for f in (G, Y[1, 0]-Y[0, 1], V.det()-M.det())]
H1 = coeff(Y[0, 1], 1)/i
second = S.solve(spatial_eq, [c, D(g), d], dict=True)[0]
first = S.solve([H1, L(H1)], [s, D(r)], dict=True)[0]
test(first[s] - y - D(x))
test(first[D(r)] - 2*y - D(D(y)) - D(x))


def reduce_jets(expr, solution):
    # The base rules contain no pivot on their right hand sides. Higher
    # spatial derivatives may introduce pivots of lower derivative order.
    for order in (2, 1, 0):
        def prolong(t):
            for _ in range(order):
                t = D(t)
            return t
        rules = {prolong(p): prolong(q) for p, q in solution.items()}
        expr = S.expand(expr.xreplace(rules))
    return expr


Z2 = coeff(V[2, 2]-M[2, 2], 2)
test(Z2 - g + 2*u - x**2 + y**2)
test(reduce_jets(D(Z2), second) - 2*(r+x)*D(x) + 2*(s+y)*D(y))
hp = -(r+x+D(y))/2
test(reduce_jets(reduce_jets(W, second) - 6*s*Z2 - 8*y*(hp**2-s**2), first))
print("W = 6 s Z2 + 8 y (h_P^2 - s^2) under the necessary lower-order equations.")

# sin(3 kz) projection. Use Laurent variable b = exp(i kz).
b = S.Symbol("b", nonzero=True)
p, k = S.symbols("p k", positive=True)
mean = S.Symbol("mean", real=True)
C1, S1 = (b+1/b)/2, (b-1/b)/(2*i)
phase = S.Symbol("delta", real=True)
Xc = 2*(S.sin(p + phase)-p*S.cos(p + phase)-p**2*S.sin(p + phase))/k**3
Ys = 2*p*(S.sin(p + phase)-p*S.cos(p + phase))/k**3
Hs = 2*p**3*S.cos(p + phase)/k**3
Ss = 2*p**3*S.sin(p + phase)/k**3
Rc = -2*(S.sin(p + phase)-p*S.cos(p + phase))/k**3-Hs
test(Ss - Ys + p*Xc)
test(Rc + Xc + p*Ys + 2*Hs)
A2 = ((Rc+Xc)*Xc + (Ss+Ys)*Ys)/2
z2 = mean + A2*(b**2+b**(-2))/2
test(i*p*b*z2.diff(b) - 2*(Rc+Xc)*C1*(-p*Xc*S1)
     + 2*(Ss+Ys)*S1*(p*Ys*C1))
wave = 6*Ss*S1*z2 + 8*Ys*S1*(Hs**2*C1**2-Ss**2*S1**2)
third = 2*i*wave.expand().coeff(b, 3)
test(third - 3*Ss*A2 - 2*Ys*(Hs**2+Ss**2))
test(third.subs({p:S.pi, phase:0}) - 16*S.pi**8/k**9)
print("The sin(3kz) coefficient at phase zero and -k eta = pi equals 16 pi^8 / k^9.")

# Check a short form and its derivative modulo cos^2 p + sin^2 p = 1.
cp, sp = S.cos(p + phase), S.sin(p + phase)
f = (2*p**2+3*sp**2)*cp - 5*p*sp
fp = -p*cp + sp*(1-2*p**2-9*sp**2)
C, Sine = S.symbols("C Sine")


def test_trig(expr):
    poly = S.expand(expr.xreplace({cp: C, sp: Sine}))
    test(S.rem(poly, C**2 + Sine**2 - 1, C))


test_trig(k**9*third + 8*p**6*f)
test_trig(f.diff(p) - fp)
test_trig(k**9*third.diff(p) + 8*p**5*(6*f+p*fp))
print("Reduced harmonic and derivative identities verified for every temporal phase.")
