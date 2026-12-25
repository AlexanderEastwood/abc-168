"""Independent diagonal one-axis computation. Use python -I polar.py with SymPy 1.14."""
import sympy as S

i = S.I
eta, z, t = S.symbols("eta z t", real=True)
a = -1/eta
I = S.eye(3)
K = S.Matrix([0, 0, 1]).hat()
P = S.diag(1, -1, 0)
Q = K*P
W = P**2
E3 = I-W
Z = W-2*E3

def check(x):
    for y in x if isinstance(x, S.MatrixBase) else [x]:
        assert S.expand(y) == 0, S.factor(y)

def coeff(x, n):
    return x.applyfunc(lambda y: y.expand().coeff(t, n))

def dot(x):
    return x.diff(eta)

def dz(x):
    return x.diff(z)

def cross(x, y):
    return (x+y).cofactor_matrix()-x.cofactor_matrix()-y.cofactor_matrix()

def gauss(x, y):
    return sum((x.row(j).cross(y.row(j)) for j in range(3)), S.zeros(1, 3))

def fun(names):
    return [S.Function(k)(eta, z) for k in names.split()]

def check_lc():
    # Exact Levi-Civita connection from closure. Spatial rows, internal columns.
    n, d, w = fun("n d w")
    L = a*S.diag(S.exp(w), S.exp(-w), S.exp(n+d))
    E, D = L.cofactor_matrix(), -i*a*S.exp(n)*L
    A = S.diag(i*S.exp(w-n)*(a+dot(w)), i*S.exp(-w-n)*(a-dot(w)),
               i*S.exp(d)*(a+dot(n)+dot(d)))
    A[0, 1] = S.exp(w-n-d)*dz(w)
    A[1, 0] = S.exp(-w-n-d)*dz(w)
    l = i*S.exp(-d)*dz(n)
    check(dz(E).row(2)+gauss(A, E))
    check(dot(E)-l*E*K-K*dz(D)-cross(A, D))
    B = A.cofactor_matrix()+K*dz(A)
    check(B[2, 2]/E[2, 2]+S.exp(-2*n)*(1-(dot(w)/a)**2+S.exp(-2*d)*(dz(w)/a)**2))
    # All twelve closure unknowns, including non-diagonal connection entries.
    H = S.Matrix(3, 3, S.symbols("x:9"))
    lvec = S.Matrix(S.symbols("l:3"))
    M = S.Matrix([*gauss(H, I), *(-lvec.hat()-cross(H, -i*I))]).jacobian([*H, *lvec])
    assert M.rank() == 12
    print("Exact coframe closure and longitudinal curvature OK. Closure rank", M.rank())

def check_longitudinal():
    # Unit k after the dilation of eta,x,y,z and amplitude rescaling.
    p, c, s, H = S.symbols("p c s H")
    def de(x):
        return -x.diff(p)+s*x.diff(c)-c*x.diff(s)
    def zero(x):
        check(S.rem(x.expand(), s**2+c**2-1, s))
    q = 2*(s-p*c)
    v = de(q)
    check(de(v)+2*v/p+q)
    n0 = p**2*s**2-p**4+H*p**3
    n2 = p*q*v/4
    zero(de(n0)+3*n0/p-p*(v**2+q**2)/4)
    zero(de(n2)+3*n2/p-p*(v**2-q**2)/4)
    # Direct N1 from the spatial curvature and coframe.
    u = fun("u")[0]
    A1 = dz(u)*Q+i*(a*u+dot(u))*P
    N1 = (cross(i*a*I, A1)+K*dz(A1))/a**2-u*P
    check(N1-((a*dot(u)-dz(dz(u)))*P+i*dz(dot(u))*Q)/a**2)
    check(-2*p**2*(v/p+q)-4*p**3*c)
    check(2*p**2*v+4*p**3*s)
    J0, J2 = 16*p**6*(c**2-s**2), 16*p**6
    zero(16*p**6*(s**2+c**2)-J2)
    rho0 = -4*n0-p**2*(v**2-q**2)-J0/12
    rho2 = -4*n2-p**2*(v**2+q**2)-J2/12
    zero(rho0-4*p**3*(p*(1+c**2-s**2)-2*s*c-H)+J0/12)
    zero(rho2-p**3*(4*s*c-4*p-4*p**3/3))
    print("Longitudinal U through order two OK, free homogeneous H included")

def check_weight():
    x, y, w, v, r = S.symbols("x y w v r")
    V = x*P+y*Q
    # W2 = general traceless, symmetric, plane-block second coefficient.
    W2 = w*P+v*Q-r*Z/2
    J = (V**2).trace()
    check((t*V+t**2*W2).det().expand().coeff(t, 4)+J*r/2)
    check(V**2-J*I/3-J*Z/6)
    def spin(X):
        return (X[0, 0]-X[1, 1])*P/2+(X[0, 1]+X[1, 0])*Q/2
    check(spin(V*W2+W2*V+(V**2-J*I/3)*V/2)-(-r+J/12)*V)
    print("Determinant and transverse spin projection of the weighted response OK")

def check_operator():
    # t below is relative order. The deformation starts at even order >= 2.
    u, b, f, g, b1 = fun("u b f g b1")
    H = i*a*I+t*(dz(u)*Q+i*(a*u+dot(u))*P)
    E, D = a**2*(I-t*u*P), -i*a**2*(I+t*u*P)
    T = b*Z+t*(f*P+i*g*Q+b1*Z)
    X, Y, R, l, M, N = fun("X Y R l M N")
    alpha = i*X*W+Y*K+i*R*E3+t*(i*M*P+N*Q)
    alpha0 = i*l
    def axial(x):
        j = -3*a*x-dot(x)
        return i*j*Z+dz(x)*K, 2*i*dz(x)
    a1, l1 = axial(b1)
    alpha += t*a1
    alpha0 += t*l1
    cl = (dot(E*T)-alpha0*E*K-K*dz(D*T)-cross(H, D*T)-cross(alpha, D))/a**2
    G = (dz(E*T).row(2)+gauss(H, E*T)+gauss(alpha, E))/a**2
    order0 = [*coeff(cl, 0), *coeff(G, 0)]
    order1 = [*coeff(cl, 1), *coeff(G, 1)]
    sol = S.solve(order0, (X, Y, R, l), dict=True)[0]
    sol1 = S.solve([x.subs(sol) for x in order1], (M, N), dict=True)[0]
    for x in order0+order1:
        check(x.subs(sol1).subs(sol))
    A0, L0 = axial(b)
    check(coeff(alpha, 0).subs(sol)-A0)
    check(alpha0.expand().coeff(t, 0).subs(sol)-L0)
    check(sol1[M]-3*b*dot(u)+u*dot(b)+dot(f)+dz(g)+3*a*(b*u+f))
    check(sol1[N]-3*b*dz(u)+u*dz(b)-dz(f)-dot(g)-3*a*g)
    # F(A)-F(Gamma). Symmetric off-diagonal opposite block must be real.
    B = K*dz(alpha)+cross(H, alpha)
    C = dot(alpha)-dz(alpha0)*E3-alpha0*H*K
    beta = (I+t*u*P)*B-i*(I-t*u*P)*C
    expr = coeff(beta+beta.T, 1)[0, 1]/(2*i)
    expr = expr.subs(sol1).subs(sol).doit().expand()
    expected = (6*(dz(b)*dot(u)-dot(b)*dz(u)-2*a*b*dz(u))
                -dot(dot(g))-dz(dz(g))-2*dot(dz(f))
                -4*a*(dz(f)+dot(g))-6*a**2*g)
    check(expr-expected)
    print("Full closure through next order and symmetric 12 curvature residual OK")
    # Use the unprojected field equations to check the leading real metric repair.
    h = fun("h")[0]
    r = -2*b-dot(b)/a
    hp = 3*a*r-dz(dz(b))/a-dot(r)
    A = i*(-a*r*W+(a*h+dot(r)+hp)*E3)+A0
    l0 = i*dz(r)+L0
    dE = a**2*(r+h)*W
    dD = -i*a**2*(r*W+(2*r+h)*E3)
    dB = K*dz(A)+cross(i*a*I, A)
    dC = dot(A)-dz(l0)*E3-l0*i*a*K
    dN = (dB+dE)/a**2
    check(dN-dN.T)
    check(dN.trace())
    check((dC+dD+i*a**2*dN).subs(dot(h), hp))
    check(dN[2, 2]-2*b)
    print("Leading-order real repair OK. Change of longitudinal U equals -4 b")
    return expr, (u, b, f, g)

def check_harmonic(expr, fields):
    p, c, s, n = S.symbols("p c s n", real=True)
    B, L = [S.Function(k)(p) for k in ("B", "L")]
    def d(x):
        return x.diff(p)-s*x.diff(c)+c*x.diff(s)
    def harm(x):
        u, b, f, g = fields
        data = {u:(1, s-p*c), b:(n-1, B), f:(n, 2*p**3*c*L), g:(n, 2*i*p**3*s*L)}
        subs = {}
        for y in x.atoms(S.Derivative):
            order, val = data[y.expr]
            for coord in y.variables:
                val = -d(val) if coord == eta else i*order*val
            subs[y] = val
        return (x.xreplace(subs).xreplace({j:v for j, (_, v) in data.items()}).subs(eta, -p)/i).expand()
    O = (6*((s-p*c)*(d(B)-2*B/p)-(n-1)*B*p*s)
         +2*p**3*(s*((n-1)**2*L-d(d(L))-2*d(L)/p)+2*(n-1)*c*(d(L)+L/p)))
    check(O-harm(expr))
    print("Top positive Fourier coefficient divided by i OK")
    j = 8*p**6
    q = (p-s*c)/(8*p**3)
    D = j**2*(q+S.Rational(1, 24))
    def evaluate(w, b, ell):
        return O.xreplace({d(d(L)):d(d(ell)), d(L):d(ell), d(B):d(b),
                           B:b, L:ell, n:2*w-1})
    basis = {}
    for w in range(2, 9):
        entries = []
        for m in range(w//2+1):
            b = -S.Rational(m, 4)*j**(w-1)*q**(m-1) if m else S.Integer(0)
            ell = -3*(w-m)*j**(w-1)*q**m
            value = evaluate(w, b, ell)
            basis[w, m] = value
            entry = value.subs({c:0, s:1}).expand()
            h = 6*(w-1)
            top = -24*w*(w-1)*(w-1-m)
            low = 6*(w-m)*((h-m)**2+h-3*m)-12*m*(h-m-1)
            check(entry-8**(w-1-m)*p**(h-2*m)*(top*p**3+low*p))
            entries.append(entry)
        mat = S.Matrix([[v.coeff(p, k) for v in entries] for k in range(6*w)])
        assert mat.rank() == len(entries)
        print("weight", w, "phase-polynomial rank", mat.rank(), "of", len(entries))
    check(S.rem((basis[2, 1]+24*p**4*((2*p**2+3*s**2)*c-5*p*s)).expand(), s**2+c**2-1, s))
    print("Cubic calibration polynomial matches the aligned wave")
    rho = -2*D/j
    d2 = evaluate(4, -j*D/2, D*(3*rho-j/4))
    check(d2-basis[4, 2]-basis[4, 1]/12-basis[4, 0]/576)
    value = d2.subs({s:1, c:0})
    check(value+64*p**13*(12*p**8-66*p**6-404*p**4-357*p**2))
    print("D^2 at sin(theta)=1", S.factor(value))
    print("D^2 at p=1 and sin(theta)=1", value.subs(p, 1))

if __name__ == "__main__":
    check_lc()
    check_longitudinal()
    check_weight()
    check_harmonic(*check_operator())
