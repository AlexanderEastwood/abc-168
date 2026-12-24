"""Exact certificates for the twelve-ray m-to-one conjugation problem."""
from fractions import Fraction as F
from math import comb


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def trp(A):
    return list(zip(*A))


def mm(A, B):
    return [[dot(row, col) for col in trp(B)] for row in A]


def zeros(n, k=None):
    return [[F(0)] * (k or n) for _ in range(n)]


def rank(A):
    """Pivot over the rationals. The rank is unchanged over the complex numbers."""
    A = [list(map(F, r)) for r in A]
    row = 0
    for j in range(len(A[0])):
        k = next((i for i in range(row, len(A)) if A[i][j]), None)
        if k is None:
            continue
        A[row], A[k] = A[k], A[row]
        v = [x/A[row][j] for x in A[row]]
        for i in range(row+1, len(A)):
            if A[i][j]:
                A[i] = [x-A[i][j]*y for x, y in zip(A[i], v)]
        row += 1
    return row


# A pair (a,b) denotes a + b*t modulo t^2 + t - 1.
def mul(x, y):
    a, b = x
    c, d = y
    return a*c+b*d, a*d+b*c-b*d


def powers(x, n):
    v = [(1, 0)]
    for _ in range(n):
        v.append(mul(v[-1], x))
    return v


def packet(m):
    n = m+1
    R = [comb(m, i) for i in range(n)]
    t = powers((0, 1), 2*m+2)
    f = powers((F(3, 5), F(1, 5)), m)[m]
    assert mul(f, powers((2, -1), m)[m]) == (1, 0)
    T = zeros(n)
    T[0][0] = T[m][m] = F(1, 12)
    for i in range(n):
        for j in range(n):
            if (i-j) % 5 == 0:
                a, b = mul(t[i+j], f)
                T[i][j] += F(5, 12)*(2*a-b)
    assert sum(T[i][i]*R[i] for i in range(n)) == 1

    # Linear constraints on (P,Q) at poles and both rings.
    rows = zeros(12, 2*n)
    rows[0][m] = rows[1][n] = 1
    for j in range(n):
        for h in range(2):
            rows[2+2*(j % 5)+h][j] = -t[j+2][h]
            rows[2+2*((j+1) % 5)+h][n+j] = t[j+1][h]
    assert rank(rows) == 12
    K = []
    for j in range(m-5):
        X, Y = zeros(2, n), zeros(2, n)
        X[0][j], X[0][j+5], X[1][j+4] = 1, 2, 5
        Y[0][j+2], Y[1][j+1], Y[1][j+6] = 5, 2, -1
        K.extend([X, Y])
    assert len(K) == 2*n-12
    if K:
        vec = [a+b for a, b in K]
        assert rank(vec) == len(K) and mm(rows, trp(vec)) == zeros(12, len(K))
    return R, T, K


def check(m):
    R, T, K = packet(m)
    if m == 5:
        print("m = 5: 12 independent constraints on 12 unknowns")
        return
    n, d = m+1, len(K)
    H = zeros(d)
    if m == 9:
        prob = F(1)
        for i, v in enumerate([5, 6, 21, 12, 12, 21, 6, 5]):
            H[i][i] = F(v, 5)
        for i, j, v in [(0, 7, -2), (1, 4, -3), (3, 6, 3)]:
            H[i][j] = H[j][i] = F(v, 5)
    else:
        prob = F(4 if m == 8 else 3, 5)
        for i in range(d):
            H[i][i] = prob * comb(m-6, i//2)
    assert H == [list(r) for r in trp(H)]
    assert all(2*row[i] > sum(map(abs, row)) for i, row in enumerate(H))
    L = [mm(trp(A), B) for A in K for B in K]
    E = [[sum(H[k//d][k % d]*L[k][i][j] for k in range(d*d))
          for j in range(n)] for i in range(n)]

    # Equal label probabilities. On a ring, only differences divisible by 5 remain.
    assert E[0][0] == E[m][m] == prob
    t = powers((0, 1), 2*m)
    for h in range(2):
        for k in range(5):
            assert sum(E[i][j]*t[i+j][h] for i in range(n) for j in range(n)
                       if (i-j) % 5 == k) == (
                           prob * sum(R[i]*t[2*i][h] for i in range(n)) if k == 0 else 0)

    if m == 9:
        assert all(E[i][j] == (R[i] if i == j else 0)
                   for i in range(n) for j in range(n))
        W = [[int(i == j) for j in range(n)] for i in range(n)]
    else:
        # D = R^(-1) E. Check its minimal polynomial and the dual certificate.
        D = [[x/R[i] for x in row] for i, row in enumerate(E)]
        ell, mult = {6: (0, 4), 7: (F(3, 7), 2), 8: (F(4, 7), 4)}[m]
        I = [[int(i == j) for j in range(n)] for i in range(n)]
        P = [[(D[i][j]-ell*I[i][j])/(1-ell) for j in range(n)] for i in range(n)]
        assert mm(P, P) == P and sum(P[i][i] for i in range(n)) == mult
        W = [[P[i][j]/R[j] for j in range(n)] for i in range(n)]
        assert all(W[i][j] == W[j][i] for i in range(n) for j in range(n))
        for idx, M in enumerate(L):
            a, b = divmod(idx, d)
            mean = sum(M[i][j]*T[j][i] for i in range(n) for j in range(n))
            assert mean == F(int(a == b), d*comb(m-6, a//2))
            assert sum(M[i][j]*(prob*W[j][i]-mult*T[j][i])
                       for i in range(n) for j in range(n)) == 0

    # Complementary slackness fixes every coefficient of the successful map.
    r = rank([sum(mm(M, W), []) for M in L])
    assert r == d*d
    print("m =", m, "exact success", prob, "Kraus rank", d, "uniqueness rank", r)


def tetrahedron():
    # Switch to z = sqrt(2) w for both polynomial pairs.
    A = [(1, 0, 0), (0, 0, 1)]
    B = [(0, 0, 1), (0, 1, 0)]
    # Rows have common output weights 1 and sqrt(2). Pair B also
    # has a global factor sqrt(2). Thus target ratios are sqrt(2) / w.
    def pair(X, Y):
        return [[X[0][i]*Y[0][j]+2*X[1][i]*Y[1][j]
                 for j in range(3)] for i in range(3)]
    for P, Q in (A, B):
        assert Q[0] == 0
        assert all(Q[i-1] == P[i] for i in range(3))
    L = [pair(X, Y) for X in (A, B) for Y in (A, B)]
    assert rank([sum(M, []) for M in L]) == 4
    assert [[L[0][i][j]+2*L[3][i][j] for j in range(3)]
            for i in range(3)] == [[1, 0, 0], [0, 4, 0], [0, 0, 4]]
    print("Tetrahedron, m = 2: deterministic, Kraus rank 2, uniqueness rank 4")


if __name__ == "__main__":
    tetrahedron()
    for copies in range(5, 10):
        check(copies)
