"""Closure, phase elimination and second Bianchi coefficient in coordinate forms.
Use e^0=a d eta, e^j=a dx^j. Spatial/electric blocks have internal rows.
"""
import sympy as s
from itertools import combinations
i=s.I
t,x,y,z=s.symbols("eta x y z", real=True)
coords=(t,x,y,z)
a=-1/t
p=-t
f,g=[s.Function(name,real=True)(*coords) for name in ("R","I")]
Z=s.diag(1,1,-2)
st=s.eye(3)
P=s.diag(1,-1,0)
Q=s.Matrix([[0,1,0],[1,0,0],[0,0,0]])
tau=s.zeros(3,1)
e=[tau]+[st[:,j] for j in range(3)]
om=[i*a*v for v in e]
def check(expr):
    for q in list(expr) if isinstance(expr,s.MatrixBase) else [expr]:
        assert s.expand(q)==0, s.expand(q)
def Sigma(m,n):
    if m==0:return -i*a**2*e[n]
    if n==0:return i*a**2*e[m]
    return a**2*e[m].cross(e[n])
def D(A,F):
    return F.diff(coords[A])+om[A].cross(F)
def ext_eq(L):
    eq=[]
    for u,v,w in combinations(range(4),3):
        triple=tau
        for m,j,k in [(u,v,w),(v,w,u),(w,u,v)]:
            triple=triple+D(m,(f+i*g)*Z*Sigma(j,k))+L[m].cross(Sigma(j,k))
        eq.extend(list(triple))
    return s.Matrix(eq)
X=s.symbols('U:12')
trial=[s.Matrix(X[3*j:3*j+3]) for j in range(4)]
M,H=s.linear_eq_to_matrix(ext_eq(trial),X)
L=M.inv()*H
alpha=[L[3*j:3*j+3,:].expand() for j in range(4)]
check(ext_eq(alpha))
print('Closure determinant',M.det(method='domain-ge'))
def dif(m,n):
    return D(m,alpha[n])-D(n,alpha[m])
B=s.Matrix.hstack(dif(2,3),dif(3,1),dif(1,2))
C=s.Matrix.hstack(*(dif(0,j) for j in range(1,4)))
# Opposite block of Levi-Civita curvature times a^2
beta=(-(B-i*C)/2).expand()
K=(beta+beta.T)/2
J0=i*s.Matrix([beta[1,2]-beta[2,1],beta[2,0]-beta[0,2],beta[0,1]-beta[1,0]])/2
def im(v):
    return ((v-v.conjugate().xreplace({d.conjugate():d for d in v.atoms(s.Derivative)}))/(2*i)).expand()
def transverse(v):
    return v.diff(x,2)+v.diff(y,2)
check(im(K[0,0]-K[1,1])+g.diff(x,2)-g.diff(y,2))
check(im(K[0,1])+g.diff(x,y))
check(im(K[0,2]).diff(x)+im(K[1,2]).diff(y)-transverse(g.diff(z))/2)
check(im(J0[1]).diff(x)-im(J0[0]).diff(y)-3*transverse(f.diff(z))/2)
print('Verified four transverse Schouten projections.')
# Christoffel variation and order-j+1 diagonal shear, phi_j=h/eta.
u=s.Function('u')(t,z)
metric=s.diag(-a*a,a*a,a*a,a*a)
h=s.diag(0,2*a*a*u,-2*a*a*u,0)
def dGamma(m,j,k):
    inv=metric.inv()
    return sum(inv[m,l]*(h[l,k].diff(coords[j])+h[l,j].diff(coords[k])-h[j,k].diff(coords[l]))/2
            -(inv*h*inv)[m,l]*(metric[l,k].diff(coords[j])+metric[l,j].diff(coords[k])-metric[j,k].diff(coords[l]))/2
            for l in range(4))
for m in range(4):check(dGamma(m,1,2))
C0=s.Symbol('C0')
chi=C0/t
check(-(dGamma(0,1,1)-dGamma(0,2,2))*chi.diff(t)+(h[1,1]-h[2,2])*chi+2*a*u.diff(t)*chi)
print('Verified phase-detection shear and vanishing xy variation of all Christoffels.')
# Independently solve degree-one Levi-Civita closure using triangular diagonal coframe.
def dSigma(m,j):
    if m==0:return -i*a**2*u*P*e[j]
    if j==0:return i*a**2*u*P*e[m]
    return -a**2*u*P*e[m].cross(e[j])
def delta_closure():
    eq=[]
    for m,j,k in combinations(range(4),3):
        eq.extend(list(D(m,dSigma(j,k))+D(j,dSigma(k,m))+D(k,dSigma(m,j))))
    return s.Matrix(eq)
alpha1=-(M.inv()*delta_closure()).expand()
A1=s.Matrix.hstack(*(alpha1[3*j:3*j+3,:] for j in (1,2,3)))
check(alpha1[:3,:])
check(A1-u.diff(z)*Q-i*(a*u+u.diff(t))*P)
# Derive N_1 by inverting spatial curvature: B=(−I+tN_1) a² (I−tuP).
def deltaF(m,j):
    return D(m,alpha1[3*j:3*j+3,:])-D(j,alpha1[3*m:3*m+3,:])
B1=s.Matrix.hstack(deltaF(2,3),deltaF(3,1),deltaF(1,2))
N1=(B1/a**2-u*P).expand()
delta=s.Symbol('delta',real=True)
S=s.sin(p+delta)
Cos=s.cos(p+delta)
q=2*(S-p*Cos)
sol=q*s.cos(z)
def put(v):
    return v.subs(u,sol).doit().expand()
V=4*p**3*(Cos*s.cos(z)*P-i*S*s.sin(z)*Q)
check(put(N1)+V/2)
print('Verified first Levi-Civita variation and first curvature-shape coefficient.')
# Spatial row in d_A[(N+I+T) Sigma]=0. All S2 terms except divergence cancel.
A,B0,C0,D0,E,F=s.symbols("A B C D E F")
S2=s.Matrix([[A,B0,C0],[B0,D0,E],[C0,E,F]])
RHS=tau
for j in range(3):
    v=st[:,j]
    RHS-=om[j+1].cross((S2-u*N1*P)*v)+(A1*v).cross(N1*v)
    RHS+=(u*N1*P*v).diff(coords[j+1])
rhs=put(RHS).applyfunc(s.trigsimp)
target=2*p**3*(p-S*Cos)*s.cos(2*z)
assert s.simplify(s.expand_trig(rhs[2]-target.diff(z)))==0
check(rhs[:2,:])
print('Averaged second-order Bianchi projection gives',target)
# Corrected rho_2 and lambda shift by projection onto the test vector e_3.
lam=s.Symbol('lambda')
j0=16*p**6*(s.cos(2*z)+Cos**2-S**2)
assert s.trigsimp((V*V).trace()-j0)==0
# rho = −2 N2_33 + N1²_33 − tr(N1²)/3; N2_33 = S2_33+2b, b=−lambda j/4 when r=2.
rho2=4*p**3*(S*Cos-p)-s.Rational(4,3)*p**6+16*lam*p**6
check((-2*target+lam*j0-j0/12-rho2*s.cos(2*z)).diff(z))
print('Longitudinal second harmonic including W=2 correction checked.')
# Relative order one in the curvature difference. Independent complex coefficients
# after averaging the (x,y)-directions. Spin-one and axial terms at r+1 are free.
b,h0,F,G,w1,w2=[s.Function(v)(t,z) for v in ("b","h0","F","G","w1","w2")]
Jr=b*Z
Jnext=h0*Z+F*P+i*G*Q+s.Matrix([[0,0,w1],[0,0,w2],[w1,w2,0]])
om1=[alpha1[3*j:3*j+3,:] for j in range(4)]
al=[v.subs({f:b,g:0}).doit() for v in alpha]
def next_source():
    eq=[]
    for m,j,k in combinations(range(4),3):
        rem=tau
        for k0,j0,k1 in [(m,j,k),(j,k,m),(k,m,j)]:
            v=Sigma(j0,k1)
            dv=dSigma(j0,k1)
            rem=(rem+D(k0,Jnext*v+Jr*dv)+om1[k0].cross(Jr*v)+al[k0].cross(dv))
        eq.extend(list(rem))
    return s.Matrix(eq)
sol2=-(M.inv()*next_source()).expand()
al2=[sol2[3*j:3*j+3,:] for j in range(4)]
def relF(m,j):
    return D(m,al2[j])-D(j,al2[m])+om1[m].cross(al[j])-om1[j].cross(al[m])
br=B.subs({f:b,g:0}).doit()
cr=C.subs({f:b,g:0}).doit()
br1=s.Matrix.hstack(relF(2,3),relF(3,1),relF(1,2))
cr1=s.Matrix.hstack(*(relF(0,j) for j in (1,2,3)))
db=br1+u*br*P-i*(cr1-u*cr*P)
O=6*(b.diff(z)*u.diff(t)-b.diff(t)*u.diff(z)-2*a*b*u.diff(z))-G.diff(t,2)-G.diff(z,2)-2*F.diff(z,t)-4*a*(F.diff(z)+G.diff(t))-6*a**2*G
check((db[0,1]+db[1,0])/2-i*O)
print('Averaged xy factor checked with all five arbitrary complex next-order coefficients.')
# Scalar elimination at arbitrary weight. Divide by the nonzero factor Dm
# only after taking the derivatives, and test the phase p+delta = pi/2 mod 2pi.
v=s.Symbol("v",positive=True)
W,m=s.symbols("W m",integer=True)
H=6*(W-1)
r=2*(W-1)
# j_* = 8 v^6, Y = (v-s*c)/(8v^3), Dm=j_*^(W-1) Y^m
Y=(v-s.sin(v+delta)*s.cos(v+delta))/(8*v**3)
at={delta:s.pi/2-v}
check(Y.subs(at)-1/(8*v**2))
check(Y.diff(v).subs(at)+1/(8*v**3))
check(Y.diff(v,2).subs(at))
# Reproduce high harmonic extraction from O, keeping u_+, F_+, G_+ generic.
pp=s.sin(v+delta)
cc=s.cos(v+delta)
u1=pp-v*cc
L=s.Function('L')(v)
Bstar=s.Function('Bstar')(v)
F1=2*v**3*cc*L
G1=2*i*v**3*pp*L
aa=1/v
R=(6*(-i*r*Bstar*u1.diff(v)+i*Bstar.diff(v)*u1-2*aa*i*Bstar*u1)
   -G1.diff(v,2)+(r+1)**2*G1+2*i*(r+1)*F1.diff(v)
   -4*aa*(i*(r+1)*F1-G1.diff(v))-6*aa**2*G1)/i
norm=R.subs(at).xreplace({Bstar:-2*m*v**2,Bstar.diff(v):-2*m*v*(H-m+1),
    L:-3*(W-m),L.diff(v):-3*(W-m)*(H-m)/v,
    L.diff(v,2):-3*(W-m)*((H-m)**2-H-m)/v**2})
Astar=-24*W*(W-1)*(W-1-m)
Cstar=6*(W-m)*((H-m)**2+H-3*m)-12*m*(H-m-1)
check(norm-Astar*v**3-Cstar*v)
check(norm.subs({W:2,m:1})-120*v)
# G=D^2 equals G_2 + G_1/12 + G_0/576
cal=sum(coeff*norm.subs({W:4,m:j})*8**(3-j)*v**(18-2*j)
        for j,coeff in enumerate([s.Rational(1,576),s.Rational(1,12),s.S.One]))
assert cal.subs(v,1)==52160
print('All-weight projected scalar identity and D² value 52160 verified.')
