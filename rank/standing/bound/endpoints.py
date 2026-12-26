"""Sharpness controls for the residual bound. SymPy 1.14."""
import sympy as sp
p=sp.symbols("p",positive=True)
s,c=sp.symbols("s c",real=True)
f=(2*p**2+3*s**2)*c-5*p*s
g=-p*c+(1-2*p**2-9*s**2)*s
A=-4*p**6*f
B=-6*A+4*p**7*g
prime=sp.diff(A,p)+c*sp.diff(A,s)-s*sp.diff(A,c)
assert sp.expand(B+p*prime+24*p**7*s*(s**2+c**2-1))==0
print("Verified A = F3, B = -p F3' on the circle")
for term,small,large in [(A,sp.Rational(32,3),-8),(B,-sp.Rational(320,3),44)]:
    q=sp.series(term.subs({s:sp.sin(p),c:sp.cos(p)}),p,0,12)
    assert q.removeO()==small*p**10
    assert sp.expand(term.subs({s:0,c:1}))==large*p**8
    print("At delta=0 near zero:",q,"; at s=0,c=1:",large*p**8)
