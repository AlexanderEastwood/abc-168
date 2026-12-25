"""Compare the doubled Cartesian and cofactor rows as Laurent polynomials."""
from sympy import diag, expand, symbols
from independent import rows
from gauge import gauge
from ratio import pair

a, b, x, y, z = symbols('a b x y z')
d = (a, b, 1/(a*b))
plus = rows(d, (x, y, z), 2)
minus = rows(d, (-x, -y, -z), 2)
G = gauge(plus[0], minus[0])
C = diag(plus[0], minus[0])
for j in range(1, 4):
    C = C.col_join(plus[j].row_join(-minus[j]))

M, V = pair(d, (x, y, z), 2)
assert C.shape == M.shape == (32, 36)
assert G.shape == V.shape == (36, 10)
assert all(expand(t) == 0 for t in C - M)
assert all(expand(t) == 0 for t in G - V)
assert all(expand(t) == 0 for t in C*G)
print("All 1152 entries agree symbolically through order two.")
print("The ten generator columns agree. All 320 annihilation identities hold.")
