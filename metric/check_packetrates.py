"""Rational certificates for successful conjugated packets on the twelve rays."""
from fractions import Fraction as F
from itertools import product
from math import comb


def zero(n, m):
    return [[F(0)]*m for _ in range(n)]


def eye(n):
    return [[F(i == j) for i in range(n)] for j in range(n)]


def transpose(A):
    return list(zip(*A))


def matmul(A, B):
    cols = transpose(B)
    return [[sum(a*b for a, b in zip(row, col) if a and b)
             for col in cols] for row in A]


def tracepair(A, B):
    return sum(a*b for row, col in zip(A, transpose(B))
               for a, b in zip(row, col) if a and b)


def rref(A):
    C = [list(map(F, row)) for row in A]
    pivots = []
    for j in range(len(C[0])):
        i = len(pivots)
        k = next((l for l in range(i, len(C)) if C[l][j]), None)
        if k is None:
            continue
        pivots.append(j)
        C[i], C[k] = C[k], C[i]
        C[i] = [x/C[i][j] for x in C[i]]
        for l, row in enumerate(C):
            if l != i and row[j]:
                C[l] = [x-row[j]*y for x, y in zip(row, C[i])]
    return C, pivots


def inverse(A):
    n = len(A)
    I = eye(n)
    rows, piv = rref([a+b for a, b in zip(A, I)])
    assert piv == list(range(n))
    return [row[n:] for row in rows]


def nullspace(A):
    rows, piv = rref(A)
    I = eye(len(A[0]))
    for j, e in enumerate(I):
        if j not in piv:
            for i, row in zip(piv, rows):
                e[i] = -row[j]
            yield e


def mul(x, y):
    # a + b*t, where t^2 = 1-t
    a, b = x
    c, d = y
    return (a*c+b*d, a*d+b*c-b*d)


def basis(m, k, powers):
    # A Kraus matrix has k+1 rows P_j, indexed from 0.
    n = m+1
    eq = zero(12*k, n*(k+1))
    for j in range(k):
        base = 12*j
        eq[base][n*j+m] = eq[base+1][n*(j+1)] = 1
        for a, h in product(range(n), range(2)):
            eq[base+2+2*(a % 5)+h][n*j+a] = -powers[a+2][h]
            eq[base+2+2*((a+1) % 5)+h][n*(j+1)+a] = powers[a+1][h]
    K = [[v[i:i+n] for i in range(0, len(v), n)] for v in nullspace(eq)]
    if K:
        assert matmul(eq, transpose([sum(X, []) for X in K])) == zero(len(eq), len(K))
    return K


def check(m, k, d, p=0, ell=0, mult=0):
    n = m+1
    t = [(1, 0)]
    for _ in range(2*n):
        t.append(mul(t[-1], (0, 1)))
    K = basis(m, k, t)
    assert len(K) == d
    if not K:
        print(f"{m} to {k}: zero Kraus space")
        return
    # Uniform average T of normalized input coordinate columns times adjoints.
    f = (1, 0)
    for _ in range(m):
        f = mul(f, (F(3, 5), F(1, 5)))
    T = zero(n, n)
    T[0][0] = T[m][m] = F(1, 12)
    for a, b in product(range(n), repeat=2):
        if (a-b) % 5 == 0:
            x, y = mul(t[a+b], f)
            T[a][b] += F(5, 12)*(2*x-y)
    R = [comb(m, i) for i in range(n)]
    assert sum(R[i]*T[i][i] for i in range(n)) == 1
    M = [matmul(transpose(X), [[x*comb(k, j) for x in row]
                               for j, row in enumerate(Y)]) for X in K for Y in K]
    S = [[tracepair(M[i*d+j], T) for j in range(d)] for i in range(d)]
    H = [x*p/d for row in inverse(S) for x in row]
    E = [[sum(h*U[a][b] for h, U in zip(H, M)) for b in range(n)]
         for a in range(n)]
    # Check every label, including zeros of individual Kraus operators.
    assert E[0][0] == E[m][m] == p
    for h, l in product(range(2), range(5)):
        assert sum(E[a][b]*t[a+b][h] for a in range(n) for b in range(n)
                   if (b-a) % 5 == l) == (
                       p*sum(R[a]*t[2*a][h] for a in range(n)) if l == 0 else 0)
    I = eye(n)
    P = [[(E[i][j]/R[i]-ell*I[i][j])/(1-ell) for j in range(n)] for i in range(n)]
    assert matmul(P, P) == P
    assert sum(P[i][i] for i in range(n)) == mult
    W = [[P[i][j]/R[j] for j in range(n)] for i in range(n)]
    assert W == [list(row) for row in transpose(W)]
    for U in M:
        assert mult*tracepair(U, T) == p*tracepair(U, W)
    rank = len(rref([sum(matmul(U, W), []) for U in M])[1])
    assert rank == d*d
    print(f"{m} to {k}: success {p}, Kraus rank {d}, dual rank {mult}, uniqueness rank {rank}")


def tetrahedron():
    # Off-diagonal phases in the pole and three-ring convention are powers of i.
    # Each A has two eigenvalues. Check their quadratic polynomial exactly.
    powers = ((0, 0, 0, 0), (0, 0, 1, -1), (0, -1, 0, 1), (0, 1, -1, 0))
    for t, c in enumerate((2, 0, -2, 0)):
        A = [[0 if i == j else (1, 1j, -1, -1j)[(t*powers[i][j]) % 4]
              for j in range(4)] for i in range(4)]
        assert matmul(A, A) == [[3*(i == j)+c*A[i][j] for j in range(4)]
                                for i in range(4)]

    def ratio(m, k):
        # mu_m=3^(a_m/2), r=3^(-1/2). All exponents below are integral.
        a = (0, 1, 2, 1)
        l = a[m % 4]-m
        h = a[m % 4]-a[(m+k) % 4]-k
        assert l % 2 == h % 2 == 0 and l <= 0
        if l <= h:
            return F(1)
        x, y = F(3)**(l//2), F(3)**(h//2)
        return (1-x)/(1-y)

    for m, k in product(range(1, 31), repeat=2):
        p = ratio(m, k)
        assert 0 <= p <= 1
        assert (p == 1) == (m >= k+k % 2)
        assert (p > 0) == (m >= min(3, k+k % 2))
        assert ratio(m+1, k) >= p >= ratio(m, k+1)
    assert ratio(3, 3)==F(3, 4)
    assert ratio(3, 3)**2==F(9, 16) and ratio(6, 6)==1
    print("Four rays: four phase spectra and 900 exact rate comparisons")
    print("Two copies of the 3-to-3 task: independent 9/16, common label 1")


def edge_rates():
    # Coefficients in Q[x]/(x^4-5x^2+5), x=2 cos(pi/10).
    def add(*args):
        return tuple(map(sum, zip(*args)))

    def scale(c, a):
        return tuple(c*u for u in a)

    def times(a, b):
        z = [0]*7
        for i, j in product(range(4), repeat=2):
            z[i+j] += a[i]*b[j]
        for i in (6, 5, 4):
            z[i-2] += 5*z[i]
            z[i-4] -= 5*z[i]
        return tuple(z[:4])

    def sign(v):
        # Each coefficient is even or odd. Drop the common positive x.
        assert not any(v[::2]) or not any(v[1::2])
        a, b = v[::2] if not any(v[1::2]) else v[1::2]
        # Twice a+b*x^2 = (2a+5b)+b sqrt(5).
        u = 2*a+5*b
        if b < 0:
            return -1 if u <= 0 or u*u < 5*b*b else 1
        if b > 0:
            return 1 if u >= 0 or u*u < 5*b*b else -1
        return (u > 0)-(u < 0)

    one, x = (1, 0, 0, 0), (0, 1, 0, 0)
    r = (0, -1, 0, F(2, 5))
    cs = [scale(2, one), x]
    for i in range(2, 21):
        cs.append(add(times(cs[-1], x), scale(-1, cs[-2])))
    assert cs[20] == cs[0]

    # Each directed edge has the indicated one-copy phase in units pi/10.
    graph = [[] for _ in range(12)]

    def link(i, j, a):
        graph[i].append((j, a))
        graph[j].append((i, -a))

    for i in range(5):
        link(0, 1+i, 0)
        link(6, 7+i, 0)
        link(1+i, 1+(i+1) % 5, 1)
        link(7+i, 7+(i+1) % 5, -1)
        for e in (1, -1):
            link(1+i, 7+(i+2*e) % 5, e-4*i)
    assert all(len({j for j, _ in row}) == 5 for row in graph)
    walks = [[0]*20 for _ in graph]
    walks[0][0] = 1
    closed = [walks[0]]
    for l in range(1, 13):
        new = [[0]*20 for _ in graph]
        for i, row in enumerate(graph):
            for j, a in row:
                for b, v in enumerate(walks[i]):
                    new[j][(a+b) % 20] += v
        walks = new
        assert sum(map(sum, walks)) == 5**l
        closed.append(walks[0])

    def charpoly(t):
        # Newton identities using traces from closed walks at the pole.
        traces = [add(*(scale(6*v, cs[(j*t) % 20]) for j, v in enumerate(row)))
                  for row in closed]
        coeff = [one]
        for i in range(1, 13):
            coeff.append(scale(F(-1, i), add(*(times(coeff[i-j], traces[j])
                                              for j in range(1, i+1)))))
        return coeff

    special = []
    for m in range(1, 10):
        for k in range(1, m+1):
            if (m, k) == (9, 1):
                continue
            poly = charpoly(m+k)
            u = scale(5, one)
            for _ in range(m-k):
                u = times(u, r)
            powers = [one]
            for _ in range(12):
                powers.append(times(u, powers[-1]))
            shifted = [add(*(scale(comb(12-i, j), times(poly[i], powers[12-i-j]))
                             for i in range(13-j))) for j in range(13)]
            assert sign(shifted[0]) != 0
            if not all(sign(c) >= 0 for c in shifted):
                special.append((m, k))
    assert special == [(6, 1), (7, 1), (8, 1), (8, 2), (9, 2), (9, 3), (9, 4)]
    print("44 nondeterministic compression residues. Faster decay at", special)


if __name__ == "__main__":
    for m, k in [(5, 1), (7, 2), (8, 3), (9, 5), (10, 11)]:
        check(m, k, 0)
    check(6, 1, 2, F(3, 5), F(0), 4)
    check(7, 1, 4, F(3, 5), F(3, 7), 2)
    check(8, 1, 6, F(4, 5), F(4, 7), 4)
    check(8, 2, 3, F(4, 5), F(4, 7), 4)
    for k in (2, 3, 4):
        check(9, k, 10-2*k, F(9, 10), F(9, 14), 6)
    tetrahedron()
    edge_rates()
