"""Independent term-by-term check of normalisation and cube-root separation."""
from sympy import symbols, expand, Poly

Z = symbols('A B C')
r = symbols('r0:3', nonzero=True)  # independent formal cube roots
K = symbols('K0:3')
m = symbols('m',nonzero=True)
u = symbols('u')
d = symbols('d0:3')
terms = 0
for i in range(3):
    j,l=(i+1)%3,(i+2)%3
    A,B,C = Z[i],Z[j],Z[l]
    a,b,c = A/m,B/m,C/m
    x,y = K[i]/r[i],K[j]/r[j]
    v,w = K[i]**2*r[i],K[j]**2*r[j]
    expr = (b-c)**2*(a**4*x**4+4*a**2*(a*(a+b+c)-3*b*c)*x**2)
    expr += 2*a*b*(a*b*(a-c)*(b-c)-4*c**2*(a-b)**2)*x**2*y**2
    p = (B-C)**2*(A**2*v**2+4*A*(A*(A+B+C)-3*B*C)*v)
    p += 2*(A*B*(A-C)*(B-C)-4*C**2*(A-B)**2)*v*w
    assert expand((m**6*expr-p).subs({Z[h]:r[h]**3 for h in range(3)})) == 0
    terms += p.subs({Z[h]:u+d[h] for h in range(3)})
P = Poly(terms,*r)
assert len(P.terms()) == 9
for exponent, coeff in P.terms():
    assert sum(exponent)<=2 and Poly(coeff,u).degree()<=2
    assert max(exponent)<3
for i in range(3):
    assert expand(P.coeff_monomial(r[i]**2)-
         K[i]**4*(u+d[i])**2*(d[(i+1)%3]-d[(i+2)%3])**2) == 0
print("All normalized terms agree. Nine distinct phase exponents.")
print("All coefficient degrees at most two. Every pure fourth power separated.")
