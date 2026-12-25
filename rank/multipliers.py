"""Linearized multiplier source checks on diagonal backgrounds. Run beside transport.py."""
from sympy import Matrix, diag, symbols, eye, zeros, I as ii
from transport import X0, E0, k, T0, h, r, t, cof, cross, jac, stack, I

X, E = diag(*X0), diag(*E0)
B = -diag(*cof(X0))
CB = diag(*cof(-cof(X0)))
def entries(A):
    return A.reshape(9,1)
def pair(U,V):
    return stack(entries(U), entries(V))
def zero(M):
    assert not any(M.expand())

# Variation of the magnetic field has both the curl and the cofactor term.
dX = eye(18)[:9,:]
dE = eye(18)[9:,:]
Z = Matrix(symbols('u:18'))
U,V = (dX*Z).reshape(3,3), (dE*Z).reshape(3,3)
dB = -cross(k)*U-(jac(X0)*entries(U)).reshape(3,3)
S = V*B.T+E*dB.T
rows = h.subs(t,0)
zero(stack(*(Matrix([S[i,j]-S[j,i]]) for i in I for j in range(i+1,3)))-rows[3:6,:]*Z)
zero(Matrix([S[i,j]+S[j,i] for i in I for j in range(i,3)])-r.subs(t,0)*Z)
# All nine electric variations with an arbitrary symmetric multiplier.
a,b,c,d,e,f = xi = symbols('w:6')
Xi = Matrix([[a,b,c],[b,d,e],[c,e,f]])
F = Xi.multiply_elementwise(V*B.T)
grad = Matrix([sum(F).diff(v) for v in Z[9:,:]])
zero(grad-entries(Xi*B))
assert B.det() == -X.det()**2
print("Metric rows, vector skew rows and the conjugate electric equation verified.")

# A scalar lapse perturbation and three real shift perturbations have the same
# Fourier coefficients in both sectors, with conjugate coefficients at -k.
dXdt = diag(*cof(E0))
dEdt = diag(*(jac(X0)[::4,::4]*cof(-cof(X0))))
lapse = stack(*(pair(dXdt,dEdt+sign*cross(k)*CB) for sign in (1,-1)))
zero(lapse-T0[:,9])
coefficients = eye(10)
for j,idx,sign in [(6,2,1),(7,1,-1),(8,0,1)]:
    v = eye(3)[:,idx]
    lie = ii*pair(k*v.T*X, (k.dot(v)*eye(3)-v*k.T)*E)
    # D_alpha = skew(EB^T)_alpha - A_alpha^i G_i, with G_i/i in h.
    coef = zeros(10,1)
    coef[j] = -ii*sign
    coef[idx] = -ii*X0[idx]
    coef[idx+3] = ii*X0[idx]
    coefficients[:,j] = coef
    zero(stack(lie,lie)-T0*coef)
    # Independent complexified Gauss amplitudes in the paired sectors.
    for sector,ksign in enumerate((1,-1)):
        col = zeros(36,1)
        col[sector*18:(sector+1)*18,:] = pair(-X*cross(v)-ksign*k*v.T,-E*cross(v))
        zero(col-T0[:,idx+3*sector])
assert coefficients.det() == -ii
print("Gauss, Lie derivative and lapse sources verified in both sectors.")
print("The generator coefficient determinant for six rotations, three shifts and lapse is nonzero.")
