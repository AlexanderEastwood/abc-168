"""A worked example for Section 4.1 of the rank-26 preprint.

Run with SymPy 1.14. Only the time series is truncated. The transverse
entry b and the wave component z stay symbolic. No precomputed rank matrix is used.
"""

import sympy as sp

t, z = sp.symbols("t z", real=True)
b = sp.Symbol("b", positive=True)
I = sp.eye(3)
zero = sp.zeros(3)


def coefficient(matrix, n):
    return matrix.applyfunc(lambda entry: entry.expand().coeff(t, n))


def J(Y):
    return sp.trace(Y) * I - Y.T


def sector(s):
    D = sp.diag(1 / b, b, 1)
    R = D.inv()
    p = sp.Matrix([0, 0, z])
    U = sp.diag(0, 1, 0)
    V = sp.diag(0, b * (2 - b), b)
    V[1, 0] = b * s * z

    def M(Y):
        return J(Y) + s * p.hat() * Y

    # Initial Gauss, determinant, symmetry and metric reality equations.
    W = V - D * U
    for l, i, j in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        assert W[i, j] - W[j, i] + s * (p.T * V)[l] == 0
    assert (sp.trace(R * V) - sp.trace(M(U))).expand() == 0
    assert V + D * M(U).T == sp.diag(1 / b, b * (2 - b), b + 1)

    # t is the normalized time for the prime derivative in Eq. (2.5).
    # Match t^n in the ODE to determine the coefficient of t^(n+1).
    for n in range(3):
        S = sp.trace(R)
        rhs = (
            3 * I - S * D,
            S * R - 3 * R**2,  # differentiate R = D^(-1)
            -R * p,
            R * (sp.trace(R * V) * I - V.T * R - U),
            J(U) + M(J(M(U))) + (R - S * I) * V,
        )
        D, R, p, U, V = (
            old + coefficient(rate, n) * t ** (n + 1) / (n + 1)
            for old, rate in zip((D, R, p, U, V), rhs)
        )
        assert coefficient(D * R - I, n + 1) == zero
    return V + D * M(U).T


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    residual = sector(1) - sector(-1)
    value = -8 * z * (b - 1) ** 2
    third = sp.Matrix([[0, value, 0], [value, 0, 0], [0, 0, 0]])
    for n, target in enumerate((zero, zero, zero, third)):
        actual = sp.factorial(n) * coefficient(residual, n)
        assert (actual - target).applyfunc(sp.expand) == zero, (n, actual)
        print(
            f"Order {n}: (1,2) entry = {sp.factor(actual[0, 1])}, full matrix checked"
        )
