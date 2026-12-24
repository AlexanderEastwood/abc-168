"""Exact checks for contrasttest.md. Python 3.9+, standard library only."""
from fractions import Fraction as Q
from itertools import product

axis = range(3)
alpha = Q(1, 6)


def matrix(f):
    return tuple(tuple(Q(f(i, j)) for j in axis) for i in axis)


def add(*args):
    return matrix(lambda i, j: sum(x[i][j] for x in args))


def scale(s, x):
    return matrix(lambda i, j: s*x[i][j])


def mul(x, y):
    return matrix(lambda i, j: sum(x[i][k]*y[k][j] for k in axis))


def tr(x):
    return sum(x[i][i] for i in axis)


def dot(x, y):
    return sum(x[i][j]*y[i][j] for i, j in product(axis, repeat=2))


def adj(x):
    return tuple(zip(*x))


def comm(x, y):
    return add(mul(x, y), scale(-1, mul(y, x)))


I = matrix(lambda i, j: i == j)
P = matrix(lambda i, j: i == j == 0)
T = add(P, scale(Q(-1, 3), I))
zero = scale(0, I)


def R(L, theta):
    return scale(alpha, add(L, scale(-tr(L)/3, I), scale(dot(T, L), T),
                            scale(theta, comm(P, L))))


def cost(L, theta):
    return dot(L, R(L, theta))


def unit(k):
    # Rational unit vectors in one meridian.
    t = Q(k, 7)
    return ((1-t*t)/(1+t*t), 2*t/(1+t*t), Q(0))


def integrate(values):
    # Integrate the Lagrange interpolant in p = n_1^2.
    val = 0
    for p, y in values.items():
        c = [y]
        for q in values:
            if p != q:
                c = [(a-q*b)/(p-q) for a, b in zip([0]+c, c+[0])]
        val += sum(a/(2*j+1) for j, a in enumerate(c))
    return val


def linear(D, theta):
    A = scale(Q(1, 2), add(D, scale(-theta, comm(P, D))))
    Z = R(A, theta)
    assert Z == adj(Z) and add(A, adj(A)) == D
    F = cost(A, theta)
    G = -dot(Z, mul(adj(A), A))
    return F, G


def quartic(D):
    # Expand exp(d^2 K) sqrt(I+dD) through third order. The identity
    # is in the kernel, so those terms determine the fourth cost term.
    C = comm(D, R(D, 0))
    K = scale(1/(8*alpha), C)
    assert adj(K) == scale(-1, K) and R(K, 0) == scale(Q(1, 8), C)

    def coeff(Y):
        A = scale(Q(1, 2), D)
        B = add(scale(Q(-1, 8), D), Y)
        E = add(scale(Q(1, 16), D), mul(Y, A))
        return cost(B, 0) + 2*dot(R(A, 0), E)

    benefit = coeff(zero) - coeff(K)
    assert benefit == dot(C, C)/(64*alpha)
    assert coeff(scale(2, K)) == coeff(zero)
    U = scale(4, K)
    B4 = cost(U, 0)
    B5 = dot(R(D, 0), mul(U, U)) + 2*dot(R(U, 0), mul(U, D))
    return benefit, (B5-B4)/16


def examples():
    fourth, fifth = {}, {}
    for theta in [Q(j, 8) for j in range(-7, 8)]:
        assert R(I, theta) == zero
        for i, j in product(axis, repeat=2):
            Y = matrix(lambda a, b: a == i and b == j)
            assert R(Y, -theta) == adj(R(adj(Y), theta))
        second, difference = {}, {}
        for k in range(8):
            v = unit(k)
            D = matrix(lambda i, j: v[i]*v[j])
            assert mul(D, D) == D and tr(D) == 1
            p = D[0][0]
            F, G = linear(D, theta)
            F2, G2 = linear(add(I, scale(-1, D)), theta)
            assert F == F2 and G-G2 == F+2*G
            assert (F+2*G) == alpha*theta*p*(p-1)*(
                18*p-6+(3*p+2)*theta+18*(2*p-1)*theta**2)/36
            second[p] = F
            difference[p] = G-G2
            if not theta:
                fourth[p], fifth[p] = quartic(D)
                assert fourth[p] == alpha*(p-Q(1, 3))**2*p*(1-p)/32
        assert len(second) == 8
        assert integrate(second) == alpha*(17-6*theta**2)/90
        assert integrate(difference) == alpha*theta*(18*theta**2-23*theta-12)/1890
    assert integrate(fourth) == alpha/3780
    assert integrate(fifth) == -43*alpha/748440
    print("120 orientation and verifier pairs, linearized multipliers and complementary costs")
    print("15 exact spherical averages, derivative at theta=0 divided by alpha:", Q(-12, 1890))
    print("Reciprocal fourth-order improvement divided by alpha:", integrate(fourth)/alpha)
    print("Reciprocal fifth-order contrast divided by alpha:", integrate(fifth)/alpha)


if __name__ == "__main__":
    examples()
