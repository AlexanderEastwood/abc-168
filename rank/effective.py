"""Check the order bookkeeping and an exact toy elimination for effective.md."""
from sympy import Matrix, Poly, expand, factor, symbols

# Degree counts for jets. A spatial derivative does not increase degree.
x = e = 1
b = max(x, 2*x)
x_t = 2*e
e_t = max(2*b, x+2*b)
reality = [e+b]
for _ in range(3):
    reality.append(reality[-1] + max(x_t-1, e_t-1))
harmonic = 4*(e+b)
clock = (2*e + b + 3*e) + 6*e
assert (reality, harmonic, clock) == ([3, 7, 11, 15], 12, 13)
order = 1 + 3
degree = 2*(max(reality[-1], harmonic, clock) - 1 + order + 1)
assert degree == 38 <= 40
n = 18 + 3 + 2*36
N = 2*order * (42 + 39*n) * 40**n
loss = (N-2*order)//2
assert 2 + 2*(loss+order) + 6 == N+8
print('Reality degree bounds:', reality)
print('Harmonic and clock polynomial degrees:', harmonic, clock)
print('Square objective degree bound:', degree)
print('Number of box variables:', n)
print('Digits in the sufficient input derivative count:', len(str(N+8)))

# On [-1,1] for 0<t<1, min R=t^4 at the interior point z=t.
# Use a cubic perturbation with D=2, hence the list of monomials [1,z].
z, t, eps, y = symbols('z t eps y')
R = (z-t)**2+t**4
P = R + eps*z**3
g = Poly(P.diff(z), z, domain='EX')
def reduce_row(p):
    rem = Poly(p, z, domain='EX').rem(g)
    return [rem.nth(0), rem.nth(1)]

A = Matrix([reduce_row(P), reduce_row(z*P)])
chi = expand(A.charpoly(y).as_expr())
least = min(term.as_powers_dict().get(eps, 0) for term in chi.as_ordered_terms())
p = factor(chi.coeff(eps, least))
assert p != 0 and p.subs(y, t**4) == 0
print('Interior toy face limiting polynomial:', p)
for endpoint in [-1, 1]:
    q = (y-P).subs({z: endpoint, eps: 0})
    assert expand(q.subs(y, t**4)) == expand(-(endpoint-t)**2)
print('Both toy vertex polynomials checked.')
