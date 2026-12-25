"""Independent local tensor checks for the standing-wave review.

Run with python -I forms.py in a SymPy 1.14 environment.
Internal vectors are columns. All components use the coordinate coframe,
without switching to an orthonormal frame until the last projection.
"""
import sympy as S
from itertools import combinations

I = S.I
eta, x, y, z = coords = S.symbols('eta x y z', real=True)
p = -eta
a = 1/p
E = S.eye(3)
P, Z = S.diag(1, -1, 0), S.diag(1, 1, -2)
Q, R, U = [E[:,i] * E[j,:] + E[:,j] * E[i,:] for i,j in combinations(range(3), 2)]
planes = list(combinations(range(4), 2))
triples = list(combinations(range(4), 3))

# Algebraic curvature tensor with one Bianchi relation in bivector index notation.
def verify_riemann():
    H = S.Matrix(3,3, S.symbols('h:9'))
    H[2,2] = -H[0,0]-H[1,1]
    def sym(prefix):
        return S.Matrix(3, 3, lambda i,j: S.Symbol(prefix+str(min(i,j))+str(max(i,j))))
    left, right = sym('l'), sym('r')
    blocks = left.row_join(H).col_join(H.T.row_join(right))
    pairs = [(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
    def bv(i,j):
        if i == j: return S.zeros(6,1)
        if (i,j) in pairs: return S.eye(6)[:,pairs.index((i,j))]
        return -bv(j,i)
    mink = S.diag(-1,1,1,1)
    ric = S.Matrix(4,4,lambda i,j: sum(mink[d,d]*(bv(d,i).T*blocks*bv(d,j))[0] for d in range(4)))
    sch = (ric-mink*(mink*ric).trace()/6)/2
    F = -I*blocks[:3,:]-blocks[3:,:]
    beta = (F[:,3:]-I*F[:,:3])/2
    sig = (F[:,3:]+I*F[:,:3]).trace()/2
    check(sch[0,0] - sig/6 + beta.trace()/2)
    for i in range(3):
        j,k = (i+1)%3, (i+2)%3
        check(sch[0,i+1]-I*(beta[j,k]-beta[k,j])/2)
    check(sch[1:,1:] - (beta+beta.T)/2 + (sig/6+beta.trace()/2)*E)
    print('All Schouten contractions on the 20-dimensional curvature space pass.')

def check(arr):
    if not isinstance(arr,S.MatrixBase):
        arr = [arr]
    for expr in arr:
        assert S.expand(expr) == 0, S.simplify(expr)

# Derive the chiral connection directly by solving all four 3-form
# coefficients for each internal index. Factor a^2 out of all 2-forms.
def sigma(strain, background=False):
    if background:
        time, space = E, E
    else:
        time, space = strain, strain.trace()*E - strain
    return {(0,i+1):-I*time[:,i] for i in range(3)} | {
        (1,2):space[:,2], (1,3):-space[:,1], (2,3):space[:,0]}

def exterior(A, F):
    def cov(i,j,k):
        V = F[j,k]
        return V.diff(coords[i]) + (2*a if i==0 else 0)*V + A[:,i].cross(V)
    return S.Matrix.vstack(*(cov(i,j,k)-cov(j,i,k)+cov(k,i,j) for i,j,k in triples))

def bracket(A,F):
    return exterior(A,F)-exterior(S.zeros(3,4),F)

def action(W,F):
    return {key:W*val for key,val in F.items()}

def add(*F):
    return {k:sum((f[k] for f in F), start=S.zeros(3,1)) for k in planes}

zero = S.zeros(3,4)
S0 = sigma(E,True)
closure = S.Matrix.hstack(*(bracket(S.eye(12)[:,i].reshape(3,4), S0) for i in range(12)))
assert closure.rank() == 12
inv = closure.inv()
def solve(tensor):
    return (-inv*tensor).reshape(3,4).applyfunc(S.expand)

def Fdiff(A,alpha):
    return { (i,j):alpha[:,j].diff(coords[i])-alpha[:,i].diff(coords[j])
        + A[:,i].cross(alpha[:,j]) + alpha[:,i].cross(A[:,j]) for i,j in planes }
def quadratic(A,B):
    return { (i,j):A[:,i].cross(B[:,j])+B[:,i].cross(A[:,j]) for i,j in planes }

def projection(F, correction=None):
    def split(field):
        return (S.Matrix.hstack(field[2,3], -field[1,3], field[1,2]),
            S.Matrix.hstack(*(field[0,i] for i in (1,2,3))))
    B,C = split(F)
    if correction is not None:
        # First strain is trace free and diagonal. The basis of magnetic
        # 2-forms has variation -uP and the electric basis +uP.
        lower, strain = correction
        Bl,Cl = split(lower)
        B = B+Bl*strain
        C = C-Cl*strain
    return (B-I*C).applyfunc(S.expand) # twice a^2 opposite in internal rows

def field(name):
    return S.Function(name)(eta,z)

def main():
    verify_riemann()
    G0 = solve(exterior(zero,S0))
    check(G0-S.zeros(3,1).row_join(I*a*E))
    print('Closure rank 12. de Sitter chiral connection recovered.')
    b = S.Function('b')(eta,x,z)
    A0 = solve(exterior(G0,action(b*Z,S0)))
    O = projection(Fdiff(G0,A0))
    check((O[1,1]-O[0,0])/2 + b.diff(x,x))
    check(-(O[0,2]+O[2,0])/4-b.diff(x,z)/2)
    check(-I*(O[2,0]-O[0,2])/4-3*I*b.diff(x,z)/2)
    print('All three coordinate Schouten rows pass for arbitrary complex b(eta,x,z).')
    b,u,f,g,d,m,l = map(field,'bufgdml')
    D = u*P
    S1 = sigma(D)
    G1 = solve(exterior(G0,S1))
    check(G1-S.zeros(3,1).row_join(u.diff(z)*Q+I*(a*u+u.diff(eta))*P))
    A0 = solve(exterior(G0,action(b*Z,S0)))
    T1 = f*P+I*g*Q+d*Z+m*R+l*U
    A1 = solve(exterior(G0,add(action(T1,S0),action(b*Z,S1))) +
        bracket(G1,action(b*Z,S0))+bracket(A0,S1))
    r0 = Fdiff(G0,A0)
    r1 = add(Fdiff(G0,A1),quadratic(G1,A0))
    O = projection(r1,(r0,D))
    expected = 6*(b.diff(z)*u.diff(eta)-b.diff(eta)*u.diff(z)-2*a*b*u.diff(z))
    expected -= g.diff(eta,eta)+g.diff(z,z)+2*f.diff(z,eta)
    expected -= 4*a*(f.diff(z)+g.diff(eta))+6*a*a*g
    check((O[0,1]+O[1,0])/2-I*expected)
    print('xy response from 12-row inversion passes for arbitrary u,b and all five complex T_{r+1} components.')
    # Third spatial row of Bianchi, without comparing two solutions.
    h = S.Matrix(3,3,lambda i,j:S.Symbol('h'+str(min(i,j))+str(max(i,j))))
    D = u*P+h/2
    S1 = sigma(D)
    G1 = solve(exterior(G0,S1))
    A,B = field('A'),field('B')
    N1 = A*P+B*Q
    src = (exterior(G0,action(N1,S1))+bracket(G1,action(N1,S0)))[11]
    diff = S.expand(src-2*(I*u.diff(eta)*B-u.diff(z)*A))
    check(diff)
    print('With general H, difference in the third spatial row from 2(i u\' B-u_z A) is',diff)
    s,c = S.symbols('s c')
    val = 2*(I*(-2*p*s*S.cos(z))*2*I*p**3*s*S.sin(z)-(-2*(s-p*c)*S.sin(z))*(-2*p**3*c*S.cos(z)))
    check(S.expand(val-8*p**3*(p-s*c)*S.sin(z)*S.cos(z)).subs(s**2,1-c**2))
    print('The source is 4 p^3(p-sc) sin 2z exactly. No metric repair is used.')

def verify_einstein():
    v,d,w = map(field,'vdw')
    e=S.exp
    g = a**2*S.diag(-e(2*v),e(2*w),e(-2*w),e(2*(v+d)))
    def dx(v,index): return v.diff(coords[index])
    inds=range(4)
    def christ(idx,row,col):
        return S.cancel((dx(g[idx,col],row)+dx(g[idx,row],col)-dx(g[row,col],idx))/(2*g[idx,idx]))
    gamma = {(i,j,k):christ(i,j,k) for i in inds for j in inds for k in inds}
    def residual(i,j):
        return sum(dx(gamma[k,i,j],k)-dx(gamma[k,k,j],i)
            + sum(gamma[k,k,l]*gamma[l,i,j]-gamma[k,i,l]*gamma[l,k,j] for l in inds)
            for k in inds) - 3*g[i,j]
    Dt = 3*a*(e(2*v)-1)
    vt = (w.diff(eta)**2+e(-2*d)*w.diff(z)**2)/(2*a)-Dt/2
    wtt = e(-2*d)*(w.diff(z,z)-d.diff(z)*w.diff(z))-(2*a+Dt)*w.diff(eta)
    def ev(expr):
        return expr.xreplace({
            v.diff(eta,eta):vt.diff(eta),d.diff(eta,eta):Dt.diff(eta),
            v.diff(eta,z):vt.diff(z),d.diff(eta,z):Dt.diff(z)
        }).xreplace({w.diff(eta,eta):wtt}).xreplace({d.diff(eta):Dt,v.diff(eta):vt})
    C = a*v.diff(z)-w.diff(eta)*w.diff(z)
    target=(C.diff(z)-d.diff(z)*C)/a
    for i in inds:
        for j in range(i,4):
            val = {(0,0):e(-2*d)*target,(3,3):-target,(0,3):2*C}.get((i,j),0)
            check(ev(residual(i,j))-val)
    check(ev(C.diff(eta)) - a*(1-3*e(2*v))*C)
    print('Christoffel calculation passes all ten Einstein residuals and momentum propagation.')

def verify_wave_repair():
    G0 = solve(exterior(zero,S0))
    delta = S.Symbol('delta',real=True)
    c,s = S.cos(p+delta),S.sin(p+delta)
    u = 2*(s-p*c)*S.cos(z)
    V=4*p**3*(c*S.cos(z)*P-I*s*S.sin(z)*Q)
    S1 = sigma(u*P)
    G1 = solve(exterior(G0,S1))
    test = add(Fdiff(G0,G1),action(a*a*E,S1),action(a*a*V/2,S0))
    for val in test.values(): check(val)
    print('Prescribed V recovered directly from linearized Levi-Civita curvature in all 18 components.')
    b,h=map(field,'bh')
    v = -2*b-b.diff(eta)/a
    ht = 3*a*v-b.diff(z,z)/a-v.diff(eta)
    ds = sigma(S.diag(0,0,v+h))
    for j in (1,2,3):
        ds[(0,j)] += v*S0[0,j]
    source = add(ds,action(b*Z,S0))
    change = solve(exterior(G0,source))
    residual=add(Fdiff(G0,change),action(a*a*E,source))
    subs = {h.diff(eta,eta):ht.diff(eta),h.diff(eta,z):ht.diff(z),h.diff(eta):ht}
    for val in residual.values(): check(val.xreplace(subs))
    print('Metric repair passes all 18 curvature rows for arbitrary b(eta,z) and h initial profile.')

def weight_two():
    lam,mu,A,B,t=S.symbols('lambda mu A B t')
    V=A*P+B*Q
    Y=S.Matrix(3,3,lambda i,j:S.Symbol('q'+str(min(i,j))+str(max(i,j))))
    rho=S.Symbol('rho')
    Y[1,1]=-Y[0,0]-rho
    Y[2,2]=rho
    # Differentiate the action on an unconstrained symmetric X by a direct determinant expansion.
    X=S.Matrix(3,3,lambda i,j:S.Symbol('x'+str(min(i,j))+str(max(i,j))))
    H=3*X/X.trace()-E
    density = X.trace()*(mu*(H**2).trace()**2+lam*(H[:,0].cross(H[:,1])).dot(H[:,2]))
    sub={X[i,j]:E[i,j]+t*V[i,j]+t**2*Y[i,j] for i in range(3) for j in range(i,3)}
    grad=S.Matrix(3,3,lambda i,j: (density.diff(X[i,j])/(1 if i==j else 2)).xreplace(sub))
    response=(-grad*(E+t*V/2)/2).applyfunc(lambda expr:S.expand(expr).series(t,0,4).removeO())
    j=(V**2).trace()
    b=-lam*j/4
    ell=-6*mu*j+(3*rho/2-j/8)*lam
    check(response.applyfunc(lambda f:f.coeff(t,0)+t*f.coeff(t,1)+t*t*f.coeff(t,2))-t*t*b*Z)
    extra=response.applyfunc(lambda f:f.coeff(t,3))-ell*V
    check(extra.trace())
    check(extra[0,0]-extra[1,1])
    check(extra[0,1])
    print('Weight two from differentiating the determinant on all six symmetric directions passes with general Y.')
    # At the positive second harmonic, write y for (p-sc)/(8p^3),
    # not the spatial coordinate. Reinsert the order-two repair before sampling.
    yvar,jstar=S.symbols('yvar jstar')
    rhostar=jstar*(-2*yvar-S.Rational(1,12)+lam)
    Lstar=-6*mu*jstar+(3*rhostar/2-jstar/8)*lam
    d0=mu+lam/24-lam**2/4
    check(Lstar+3*jstar*(2*d0+lam*yvar))
    print('Weight-two nonlinear correction d0 = mu + lambda/24 - lambda^2/4 passes.')

def verify_gauge():
    # Fourier symbol aligned with axis 3. Linearize the full mixed
    # Riemann defect using coordinate Christoffels, before any contractions.
    k=S.Symbol('k',real=True)
    inds=range(4)
    h = S.Matrix(3,3,lambda i,j: S.Function('h'+str(min(i,j))+str(max(i,j)))(eta))
    metric=a*a*S.diag(-1,1,1,1)
    perturb=a*a*S.diag(0,h)
    def dx(expr,index,mode=False):
        if index==0: return expr.diff(eta)
        if mode and index==3: return I*k*expr
        return S.Integer(0)
    def term(g,i,j,l,mode):
        return (dx(g[i,l],j,mode)+dx(g[i,j],l,mode)-dx(g[j,l],i,mode))/2
    G0, G1 = {}, {}
    for i in inds:
        for j in inds:
            for l in inds:
                G0[i,j,l]=term(metric,i,j,l,False)/metric[i,i]
                G1[i,j,l]=S.expand((term(perturb,i,j,l,True) -
                    sum(perturb[i,b]*term(metric,b,j,l,False)/metric[b,b] for b in inds))/metric[i,i])
    def row(i,j,l,m):
        return S.expand(dx(G1[i,m,j],l,True)-dx(G1[i,l,j],m,True)
            +sum(G0[i,l,b]*G1[b,m,j]+G1[i,l,b]*G0[b,m,j]
                -G0[i,m,b]*G1[b,l,j]-G1[i,m,b]*G0[b,l,j] for b in inds)
            -int(i==l)*perturb[j,m]+int(i==m)*perturb[j,l])
    rows=[row(i,j,l,m) for i in inds for j in inds for l,m in planes]
    jets=[h[i,j].diff(eta,n) for n in range(3) for i in range(3) for j in range(i,3)]
    coeffs=S.linear_eq_to_matrix(rows,jets)[0]
    tau,l1,l2,l3=S.symbols('tau l1 l2 l3')
    residual=S.Matrix([[2*tau,0,I*k*l1],[0,2*tau,I*k*l2],
        [I*k*l1,I*k*l2,(2+eta**2*k**2)*tau+2*I*k*l3]])
    candidate=S.Matrix([residual[i,j].diff(eta,n) for n in range(3) for i in range(3) for j in range(i,3)])
    check(coeffs*candidate)
    check(coeffs.subs(k,0)[:,:6])
    for M,rank in [(coeffs,14),(coeffs.subs(k,0),12)]:
        num=M.subs({k:1,eta:-1})
        rr,cc=num.T.rref()[1],num.rref()[1]
        assert len(rr)==len(cc)==rank
        minor=S.factor(M.extract(rr,cc).det(method='domain-ge'))
        assert minor!=0 and minor.is_Mul and all(x.is_number or x.as_base_exp()[0] in (k,eta) for x in S.Mul.make_args(minor))
        print('Synchronous mixed Riemann symbol (96 by 18) rank',rank,'with witness minor',minor)

if __name__=='__main__':
    main()
    verify_einstein()
    verify_wave_repair()
    weight_two()
    verify_gauge()
