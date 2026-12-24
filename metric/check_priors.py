"""Exact primal and dual bounds on two collective rotation thresholds.

Complex matrices are represented by real blocks [[Re,-Im],[Im,Re]].
No numerical solver is used.
"""
from fractions import Fraction as F
from itertools import combinations, product


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def scale(c, A):
    return [[c*x for x in row] for row in A]


def add(*As):
    return [[sum(v) for v in zip(*rows)] for rows in zip(*As)]


def adj(A):
    return list(zip(*A))


def mul(A, B):
    return [[sum(x*y for x, y in zip(row, col) if x and y)
             for col in zip(*B)] for row in A]


def tr(A):
    return F(sum(row[i] for i, row in enumerate(A)), 2)


def positive_inverse(A):
    # Positive pivots certify positive definiteness.
    assert A == [list(row) for row in adj(A)]
    n = len(A)
    rows = [r+s for r, s in zip(A, eye(n))]
    for i in range(n):
        p = rows[i][i]
        assert p > 0
        rows[i] = [x/p for x in rows[i]]
        for j in range(n):
            c = rows[j][i]
            if j != i and c:
                rows[j] = [x-c*y for x, y in zip(rows[j], rows[i])]
    Ainv = [r[n:] for r in rows]
    assert mul(A, Ainv) == eye(n)
    return Ainv


def pauli(word, phase=0):
    # i^phase times a Pauli word, with 0,1,2,3 for X,Y,Z,I.
    d = 2**len(word)
    T = scale(0, eye(2*d))
    for i in range(2*d):
        p = phase + (i//d)
        j = i % d
        for k, a in enumerate(word):
            bit = (i >> k) & 1
            if a in (1, 2):
                p += 2*bit
            if a in (0, 1):
                j ^= 1 << k
            p += int(a == 1)
        T[j + d*(p % 2)][i] = F((-1)**(p//2))
    return T


def rotation(n, a):
    terms = []
    for word in product((a, 3), repeat=n):
        l = word.count(a)
        terms.append(scale(F(3**(n-l)*4**l, 5**n), pauli(word, l)))
    U = add(*terms)
    assert mul(U, adj(U)) == eye(len(U))
    return U


def family(n):
    d = 2**n
    I = eye(2*d)
    def two(i, j, a, b):
        word = [3]*n
        word[i], word[j] = a, b
        return pauli(word)
    def pair(a, b):
        return add(*(two(i, j, a, b) for i, j in combinations(range(n), 2)))
    A, B, C = (pair(i, i) for i in range(3))
    E = add(pair(0, 1), pair(1, 0))
    G = add(pair(0, 2), pair(2, 0), scale(-1, pair(1, 2)), scale(-1, pair(2, 1)))
    c = F(9,16) if n == 2 else F(3,16)
    coeff = [scale(F(1,d), T) for T in (
        add(I, scale(c, add(A,B)), scale(1-2*c, C)),
        scale(-4 if n == 2 else -2, C), E, G)]
    V = [rotation(n, a) for a in (0, 1)]
    for T in coeff:
        for U in V:
            assert tr(mul(T, U)) == tr(mul(T, mul(pauli([3]*n, 1), U))) == 0
    return coeff, V


def bound(n, params, lower, upper):
    s, u, w, t = [F(a, 10**14) for a in params]
    assert 0 < t < 1
    basis, (X, Y) = family(n)
    T = add(*(scale(a, M) for a, M in zip([1,s,u,w], basis)))
    assert tr(T) == 1
    I = eye(len(T))
    if n == 2:
        # The trial density vanishes on the singlet. Give it inverse
        # extension 1 there to realize the correct dual slope.
        Q = scale(F(1,4), add(I, *(scale(-1, pauli([j,j])) for j in range(3))))
        assert mul(Q,Q) == Q and mul(T,Q) == scale(0,I)
        assert mul(Q,X) == mul(Q,Y) == Q
    else:
        Q = scale(0,I)
    inv = positive_inverse(add(T,Q))
    values, slopes = [], []
    for sign in (1,-1):
        W = add(X, scale(sign, Y))
        D = mul(mul(add(T,Q), adj(W)), inv)
        assert mul(D,T) == mul(T,adj(W))
        R = mul(D,W)
        linear = scale(F(1,2), add(R,adj(R),scale(-1,mul(adj(D),D))))
        values.append(tr(mul(T,linear)))
        slopes.append([tr(mul(H,linear)) for H in basis])
    a,b,c,d = [t*x+(1-t)*y for x,y in zip(*slopes)]
    lo, hi = a+min(0,b)-abs(c)-abs(d), max(values)
    # Convert from ratio to p0 = ratio/(ratio+2).
    assert 0 < lo <= hi
    assert F(lower,10**9) < lo/(lo+2) <= hi/(hi+2) < F(upper,10**9)
    print(n, "spins: threshold strictly between", lower, "and", upper, "billionths")


def records():
    prior = [F(1,2), F(1,4), F(1,4)]
    for complete in (False, True):
        if complete:
            d = [F(270*x,316*247) for x in (135,56,56)]
            h = F(23,270)
        else:
            d = [F(x,316) for x in (144,63,63)]
            h = F(1,9)
        assert sum(d) == F(135,158)
        # Strict diagonal dominance of C, plus normalization and optimal success.
        assert 4*h < 1
        for j in range(3):
            total = sum(d[i]*(1 if i == j else h if (i*j == 0 or complete) else 0)
                        for i in range(3))
            assert total == prior[j]
    assert 3*F(9,16) > 1
    c = F(3,5)
    assert 25*(2*c**3-c)+7*c == 0
    print("Path and complete graph: same priors, success 135/158. Path needs 3 spins.")


def joint():
    x, b = F(1,2000), F(49,1024)
    assert 2*x < 4*b*F(1,100)*(1-F(9,25))
    assert 2/(100*b) < F(1,2)
    basis, (X, Y) = family(2)
    T = add(basis[0],scale(b,basis[1]))
    I = eye(8)
    # Spectrum from the Pauli-pair Bell basis.
    c, h = F(9,16), -F(81,256)
    eig = sorted((1+c*(a+d)-h*a*d)/4 for a,d in product([-1,1],repeat=2))
    assert eig == [F(z,1024) for z in [49,175,175,625]]
    for A,B in combinations((I,X,Y),2):
        V = mul(adj(A),B)
        assert tr(mul(T,V)) == tr(mul(T,mul(pauli([3,3],1),V))) == 0
        assert abs(tr(V))/4 <= F(9,25)
    # Explicit separation for pure and full-rank mixed records.
    d = 1/(3+6*x*x)
    g = d*x*x/50
    assert (F(9,25)-F(1,10))*F(25,16) == F(13,32)
    assert F(24,25)*(F(13,32)*3-1) == F(21,100)
    assert 2*d*x*x*(F(21,1000)-F(1,100))/(1+x*x/100) > g > F(1,10**9)
    print("Two spins, weakly overlapping pure records: strict joint advantage verified.")


def main():
    bound(2, (0,-303225905268,1419536394855,46557851133866), 458602778,458602779)
    bound(3, (22807782415306,914804497718,3049400237398,29987576085460),
          338823600,338823601)
    records()
    joint()


if __name__ == "__main__":
    main()
