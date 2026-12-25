"""Slice-jet pullback check. This tests tensor identities, not a field solution."""
from sympy import I, Matrix, Rational, diag, expand, eye, factorial, symbols, zeros

t, x = symbols("t x", real=True)
# x is the linear combination y1 - y2 + 2 y3 of the spatial coordinates.
ell = Matrix([1, -1, 2])


def cross(v):
    a, b, c = v
    return Matrix([[0, -c, b], [c, 0, -a], [-b, a, 0]])


def forms(u, v):
    # A real shear and noncommuting spatial and temporal connection values.
    D = eye(3)
    D[0, 1] = v + u
    E, B = D * diag(2, 3, Rational(1, 6)), -D
    N = 2 + v + u + u**2
    s = Matrix([v + 2*u, 1 - u*v, v**2 + u**2])
    F0 = I*N*E.cofactor_matrix() - cross(s)*B
    S0 = -I*N*B.cofactor_matrix() - cross(s)*E
    A = Matrix([[u + I*v, 2*u, v], [1, v, I*u], [v, u, 2], [u, I, v]])
    return E, B, N, s, F0, S0, A


def twoform(T, H):
    # The spatial block is epsilon_{abc} H^c.
    return Matrix([[0]]).row_join(T.T).col_join((-T).row_join(-cross(H)))


E, B, N, s, F0, S0, A = forms(t, x)
a = 1 + x
b = Matrix([2 - x, x**2, x + 1])
xi = Matrix([1 + I*x, x - I, 1 + x])
for j in range(3):
    # Pull back by (t,y) -> (t,y) + eta (a(x),b(x)).
    eta = t**(j + 1) / factorial(j + 1)
    v = Matrix([a, *b])
    J = eye(4) + eta.diff(t)*v*Matrix([[1, 0, 0, 0]])
    J += eta*v.diff(x)*Matrix([[0, *ell]])
    e, h, n, _, f, g, conn = forms(t + eta*a, x + eta*ell.dot(b))

    def check(delta):
        # Polynomial identity in x, hence also valid after spatial differentiation.
        for entry in delta:
            p = expand(entry)
            assert all(p.coeff(t, r) == 0 for r in range(j + 1))

    w = eta.diff(t)
    new_N = N + w*a*N.subs(t, 0)
    new_s = s + w*(a*s.subs(t, 0) + b)
    check([J.det()*n*e.det() - new_N*E.det()])
    for old_T, old_H, H, T in (
        (f, h, B, I*new_N*E.cofactor_matrix() - cross(new_s)*B),
        (g, e, E, -I*new_N*B.cofactor_matrix() - cross(new_s)*E),
    ):
        for i in range(3):
            actual = J.T * twoform(old_T[:, i], old_H[:, i]) * J
            check(actual - twoform(T[:, i], H[:, i]))

    # For R=exp(eta [xi]), R=I+O(t^(j+1)) and
    # (partial_t R)R^{-1}=w [xi] exactly. The spatial gauge terms are higher order.
    expected = A.copy()
    expected[0, :] += w*(v.T*A.subs(t, 0) - xi.T)
    pulled = J.T*conn
    pulled[0, :] -= w*xi.T
    check(pulled - expected)
    print(f"Order {j} verified for both two-forms, the four-form and the connection.")
