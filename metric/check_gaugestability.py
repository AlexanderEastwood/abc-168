"""Exact tests for definite metrics and Yang-Mills perturbation jets."""
from fractions import Fraction as Q
from itertools import product

axes = range(4)
space = range(3)
pairs = [(0, 1), (0, 2), (0, 3), (2, 3), (3, 1), (1, 2)]


def mat(n, f):
    return [[f(i, j) for j in range(n)] for i in range(n)]


def trans(A):
    return list(zip(*A))


def mul(A, B):
    return [[sum(x*y for x, y in zip(u, v)) for v in trans(B)] for u in A]


def lin(*terms):
    return mat(len(terms[0][1]), lambda i, j: sum(c*A[i][j] for c, A in terms))


def wedge(A):
    return [[A[i][k]*A[j][l]-A[i][l]*A[j][k] for k, l in pairs] for i, j in pairs]


J = mat(6, lambda i, j: int(abs(i-j) == 3))


def spectral():
    count = 0
    for a, b in product(range(-2, 3), repeat=2):
        L = [[2, a, 0, 1], [0, 1, b, 0], [0, 0, 3, a], [0, 0, 0, 1]]
        W = wedge(L)
        vol = 6
        U = lin((Q(1, vol), mul(mul(J, trans(W)), J)))
        assert mul(U, W) == mat(6, lambda i, j: int(i == j))
        for sign, eig in product((-1, 1), [(1, 1, 1), (1, 4, 16), (5, 5, 11)]):
            M = [Q(3*x, sum(eig)) for x in eig]
            G = mat(6, lambda i, j: M[i % 3]*(i % 3 == j % 3)*
                    (1 if i//3 == j//3 else sign))
            c = 11*a-9*b
            H = lin((1, mul(mul(trans(W), G), W)), (c, J))
            K = mul(mul(U, J), W)
            groups = []
            for s in (1, -1):
                group = []
                for i in space:
                    v = mul(U, [[int(j == i)+s*int(j == 3+i)] for j in range(6)])
                    val = c+(sign*2*M[i]*vol if s == sign else 0)
                    assert mul(K, v) == [[s*x] for x, in v]
                    assert mul(mul(J, H), v) == [[val*x] for x, in v]
                    group.append(val)
                groups.append(group)
            assert min(groups[0]) > max(groups[1])
            recovered = (sum(groups[0])-sum(groups[1]))/Q(6)
            assert lin((recovered, mul(J, K))) == wedge(mul(trans(L), L))
            count += 1
    print(count, "spectral checks, both wedge signs")


def metric_jet(E, B):
    # At f=(I,I), use Sigma^T Sigma = wedge(q) + vol J.
    f = [[int(i == j % 3) for j in range(6)] for i in space]
    df = [e+b for e, b in zip(E, B)]
    T = mul(mul(df, J), trans(f))
    dv = sum(T[i][i] for i in space)/Q(3)
    M = lin((Q(1, 2), T), (Q(1, 2), trans(T)),
            (-dv, mat(3, lambda i, j: int(i == j))))
    D = mul(trans(f), df)
    dQ = lin((1, D), (1, trans(D)), (-1, mul(mul(trans(f), M), f)), (-dv, J))
    # Contract d(wedge(q)) at I to 2*dq + trace(dq)*I.
    def entry(i, j, k, l):
        if i == j or k == l:
            return 0
        if (i, j) not in pairs:
            return -entry(j, i, k, l)
        if (k, l) not in pairs:
            return -entry(i, j, l, k)
        return dQ[pairs.index((i, j))][pairs.index((k, l))]
    h = mat(4, lambda i, j: sum(entry(i, a, j, a) for a in axes)/Q(2)-dv*(i == j))
    I = mat(4, lambda i, j: int(i == j))
    check = lin((1, wedge(lin((1, I), (1, h)))), (-1, wedge(h)), (-1, wedge(I)))
    assert dQ == check
    return h


def ricci(p, C):
    # Initial velocity profile along spatial direction p, internal rows.
    assert all(row[p] == 0 for row in C)
    charge = [C[k][j]-C[j][k] for i, j, k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]]
    assert all(x == 0 for i, x in enumerate(charge) if i != p)
    # The longitudinal correction has zero second jet.
    def potential(a, b, c, mu, color):
        key = sorted((a, b, c))
        if key in ([0, 0, 0], [0, p+1, p+1]) and mu > 0:
            return C[color][mu-1]
        return 0
    jets = {}
    for a, b in product(axes, repeat=2):
        df = [[potential(a, b, i, j, s)-potential(a, b, j, i, s)
               for i, j in pairs] for s in space]
        jets[a, b] = metric_jet([v[:3] for v in df], [v[3:] for v in df])
    R = mat(4, lambda i, j: sum(jets[a, i][a][j]+jets[a, j][a][i]-
                               jets[a, a][i][j]-jets[i, j][a][a]
                               for a in axes)/Q(2))
    mean = sum(R[i][i] for i in axes)/Q(4)
    return mat(4, lambda i, j: R[i][j]-mean*(i == j))


def span():
    basis = {}
    for p in space:
        u, v = (p+1) % 3, (p+2) % 3
        for a, b, c, d in [(1, 0, 0, -1), (0, 1, 1, 0),
                           (1, 0, 0, 1), (0, -1, 1, 0)]:
            C = mat(3, lambda i, j: 0)
            C[u][u], C[u][v], C[v][u], C[v][v] = a, b, c, d
            R = ricci(p, C)
            if p == 0:
                expected = mat(4, lambda i, j: 0)
                if a == -d and a:
                    expected[2][2], expected[3][3] = -1, 1
                elif b == c and b:
                    expected[2][3] = expected[3][2] = -1
                elif a == d and a:
                    for i in axes:
                        expected[i][i] = Q(1 if i < 2 else -1, 3)
                else:
                    expected[0][1] = expected[1][0] = Q(-1, 3)
                assert R == expected
            row = [R[i][j] for i in axes for j in range(i, 4)]
            assert sum(R[i][i] for i in axes) == 0
            for j in range(len(row)):
                x = row[j]
                if x:
                    if j not in basis:
                        basis[j] = [z/x for z in row]
                        break
                    row = [z-x*w for z, w in zip(row, basis[j])]
    assert len(basis) == 9
    print("Trace-free Ricci rank from 12 transverse modes:", len(basis))


if __name__ == "__main__":
    spectral()
    span()
