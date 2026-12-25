"""Exact closure of the linearized reality rows at isotropy. Run with assertions."""
from sympy import Matrix, diag, eye, expand, factor, kronecker_product, symbols
from ranks import cross, jac, sector, stack, rank

z = symbols('z')
d = (1,1,1)
J = jac(Matrix(d))

def block(t):
    L = kronecker_product(-cross((0,0,t)),eye(3))-J
    return stack((-eye(9)).row_join(J),(J+L*J*L).row_join(-2*eye(9)))

W = diag(block(z),block(-z))

def along(rows):
    return (rows*W-z*rows.diff(z)).applyfunc(expand)

h,u = sector(d,(0,0,z),2)
g,v = sector(d,(0,0,-z),2)
C = diag(h,g)
R,T,T2 = (a.row_join(-b) for a,b in zip(u,v))
R1 = along(R)
# Raw metric variation has weight four. d/dt = x^3 d/d(log x).
assert (R1+4*R-T).applyfunc(expand).is_zero_matrix
# sector() stores the Taylor coefficient at order 2, not twice it.
assert (along(T)+7*T-2*T2).applyfunc(expand).is_zero_matrix
print("Rescaled rows recover both original time derivatives.")

B = stack(C,R,R1)
cols = sorted([0,1,2,5,6,7,8,18,19,20,23,24,25,26,3,4,9,11,14,17,10,13])
minor = factor(B[:22,cols].det(method='domain-ge'))
print("22-row minor:",minor)
assert minor==-8192*z**6
assert rank(B)==22
assert rank(stack(B,along(B)))==22
print("Exact ranks of B and [B; dB/ds along evolution] are both 22.")
print("All-order row closure on the nonzero real frequency axis.")
