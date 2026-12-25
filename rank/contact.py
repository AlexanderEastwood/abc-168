"""Exact double contact at a fully oblique frequency. Run beside independent.py."""
from sympy import Rational, expand, symbols, Poly, diag, GF, cancel
from sympy.polys.matrices import DomainMatrix
from independent import rows

d=(Rational(1,2),1,2)
t,X,R=symbols('t X R')
q=(X,10,1)
Z=[u+t for u in d]
# Third-order errors are immaterial. The moving raw frequency squares
# are R q_i (d_i/Z_i)^(2/3), multiplied by Z_i below.
V=[R*r*(u+t/3-t**2/(9*u)) for r,u in zip(q,d)]
P=0
for i in range(3):
    A,B,C=Z[i:]+Z[:i]
    v,w,_=V[i:]+V[:i]
    P+=(B-C)**2*(A**2*v**2+4*A*(A*(A+B+C)-3*B*C)*v)
    P+=2*(A*B*(A-C)*(B-C)-4*C**2*(A-B)**2)*v*w
p=Poly(11*X**3+7781*X**2+125992*X-849008,X)
assert p.is_irreducible and p.eval(5)<0<p.eval(6)
P=expand(P)
f=P.coeff(t,0)
a,b=f.coeff(R,2),f.coeff(R,1)
assert expand(a-X**2/16+103*X/2-249)==0
assert expand(b-67+17*X/4)==0
assert a.subs(X,5)<0 and b.subs(X,6)>0
r=-b/a
for i in range(3):
    n,m=cancel(P.coeff(t,i).subs(R,r)).as_numer_denom()
    assert not Poly(m,X).rem(p).is_zero
    assert Poly(n,X).rem(p).is_zero == (i<2)
print("Double order of vanishing verified at the unique positive root.")

# Modular witness obtained by first reducing the square of each frequency.
mod=89
u=49
k=(44,36,19)
assert p.eval(u)%mod==0
def red(t):
    return int(t.p)*pow(int(t.q),-1,mod)%mod
assert red(r.subs(X,u))==5
assert [n*n%mod for n in k]==[5*j%mod for j in [u,10,1]]
h=rows(d,k,2)
g=rows(d,tuple(-i for i in k),2)
M=diag(h[0],g[0])
def rank89(M):
    return DomainMatrix.from_Matrix(M.applyfunc(red)).convert_to(GF(mod)).rank()
ranks=[rank89(M)]
for i in range(1,4):
    M=M.col_join(h[i].row_join(-g[i]))
    ranks.append(rank89(M))
assert ranks==[14,20,25,26]
print("Ranks modulo 89 for the double contact:",ranks)

for d,k,expected in [
        ((Rational(1,2),1,2),(6,10,9),[14,20,25,26,26]),
        ((Rational(1,2),1,2),(1,0,0),[14,20,24,25,26]),
        ((Rational(1,2),Rational(1,2),4),(0,0,1),[14,20,22,24,26]),
        ((Rational(2,3),Rational(2,3),Rational(9,4)),(0,0,0),[8,14,19,19,19]),
        ((1,1,1),(6,10,9),[14,20,22,22,22])]:
    from independent import test
    actual,_=test(d,k,3)
    assert actual==expected
    print("QQ",d,k,actual)
