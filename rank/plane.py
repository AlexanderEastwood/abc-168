"""Two nonzero wave components. Put beside ranks.py."""
from ranks import sector, diag, stack
from sympy import symbols, cancel, expand, Matrix, Rational, diag as diagonal, eye
a,b,x,y=symbols('a b x y')
d=(a,b,1/(a*b))
h,r=sector(d,(x,y,0),2)
g,s=sector(d,(-x,-y,0),2)
# The half turn is proper. The same sign action on the two matrix entries.
T=diag(*([1,1,-1,1,1,-1,-1,-1,1]*2))
assert g*T==diag(-1,-1,1,1,-1,-1,1)*h
P=diag(1,1,-1,1,-1,1)
for u,v in zip(r,s):
    assert not any((v*T-P*u).expand())
print("Half-turn splitting verified through second derivative.")
ev=[0,1,3,5]
od=[2,4]
M=stack(h,r[0][ev,:],r[1][ev,:])
N=stack(h,r[0][od,:],r[1][od,:],r[2][od,:])
def f(a,b):
    return a*(a*b**2-1)*(a**3*b+a**2*b**2+2*a-4*b)
D=-512*b*x*y**2*(a-b)/a**2*(f(a,b)*x**2+f(b,a)*y**2)
E=16*x**3*y**3*(a-b)**2*(a*b**2-1)*(a*x**2+a-b)/(a**5*b**3)
for W,cols,target in ((M,list(range(12))+[13,17],D),(N,list(range(12)),E)):
    A=W[:len(cols),cols].applyfunc(expand)
    assert cancel(A.det(method='domain-ge')-target)==0
    print(len(cols),"minor verified.")
N2=N[list(range(11))+[12],:12].applyfunc(expand)
E2=16*x**4*y**2*(a-b)**2*(a*b**2-1)*(-a+b*y**2+b)/(a**5*b**3)
assert cancel(N2.det(method='domain-ge')-E2)==0
print("Alternate 12-minor verified.")
A,B,C,m,q,t,l,T=symbols('A B C m q t l T')
Q=A*(A+B)+2*C*(A-2*B)
# a=A/m, b=B/m, c=C/m, m^3=ABC
assert cancel((A/m)*(B/C-1)*(A/C*(A+B)/m+(2*A-4*B)/m)-A*(B-C)*Q/(m*C)**2)==0
assert expand(Q.subs({A:t,B:1,C:l*t+1-l})-(t-1)*((1+2*l)*t+4*(1-l)))==0
assert expand(Q.subs({A:1,B:t,C:l*t+1-l})-(1-t)*(4*l*t+3-2*l))==0
alpha=(1+2*l)/(4*(1-l))
beta=(3-2*l)/(4*l)
F=alpha*T*q**4+q**3+T*q+beta
P=alpha*q**6+(4*alpha*beta-2)*q**3+beta
assert cancel(F*(4*alpha*q**3+1)-F.diff(q)*(alpha*q**4+q)-P)==0
assert cancel(alpha*beta-Rational(1,4)+3/(16*l*(l-1)))==0
print("Simple-root identities verified.")
