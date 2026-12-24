"""Exact arithmetic checks for spinrays.md. Standard library only."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product


def signed_pair(x, p):
    return min(x, tuple((-a) % p for a in x))


def step(x, d, p):
    u, v = x
    y = {'A': (u, 2*u+v), 'B': (v, u+2*v), 'C': (v, 2*v-u)}[d]
    return signed_pair(tuple(a % p for a in y), p)


def label_list(p):
    return sorted({signed_pair(x, p) for x in product(range(p), repeat=2)
                   if x != (0, 0)})


def dot_label(x, y, p, choice):
    # a + b/sqrt(5)
    if p == 3:
        return (1 if x == y else Q(-1, 3)), 0
    a, b = x
    c, d = y
    det = (a*d-b*c) % 5
    if not det:
        return (1 if x == y else -1), 0
    return 0, choice*(1 if det in (1, 4) else -1)


def mul(x, y):
    a, b = x
    c, d = y
    return a*c + Q(b*d, 5), a*d+b*c


def total(xs):
    a, b = 0, 0
    for u, v in xs:
        a += u
        b += v
    return a, b


def determinant(G, left, right):
    def term(perm):
        sign = (-1)**sum(a > b for i, a in enumerate(perm) for b in perm[i+1:])
        r = (sign, 0)
        for i, j in enumerate(perm):
            r = mul(r, G[left[i]][right[j]])
        return r
    return total(term(o) for o in permutations(range(3)))


def verify(p, choice):
    xs = label_list(p)
    n = len(xs)
    G = [[dot_label(x, y, p, choice) for y in xs] for x in xs]
    for i in range(n):
        assert G[i][i] == (1, 0)
        assert total(G[i]) == (0, 0)
        for j in range(n):
            assert G[i][j] == G[j][i]
            assert (G[i][j] == (1, 0)) == (i == j)
            assert total(mul(G[i][k], G[k][j]) for k in range(n)) == mul((Q(n, 3), 0), G[i][j])
    basis = next(t for t in combinations(range(n), 3) if determinant(G, t, t) != (0, 0))
    for d in 'ABC':
        u = [xs.index(step(x, d, p)) for x in xs]
        assert sorted(u) == list(range(n))
        assert all(G[u[i]][u[j]] == G[i][j] for i, j in product(range(n), repeat=2))
        expected = (-1 if d == 'B' else 1, 0)
        assert determinant(G, basis, [u[i] for i in basis]) == mul(expected, determinant(G, basis, basis))
    print("p =", p, "frame", choice, ":", n, "distinct directions, isotropic, orientations + - +")


def cube():
    x = (1, 0)
    path = [0]
    for d in 'CCA':
        x = step(x, d, 3)
        u, v = x
        path.append(u*v % 3 if u else 3)
    assert path == [0, 3, 2, 1]
    states = {((1, 0), 1)}
    while True:
        new = {(step(y, d, 3), s*(-1 if d == 'B' else 1))
               for y, s in states for d in 'ABC'}
        if new <= states:
            break
        states.update(new)
    assert len(states) == 8
    print("CCA: slopes 0, infinity, 2, 1. Signed orbit: 8")


def fidelity():
    # Coefficients of the numerator on the four matrix units E_ab.
    for a,b,c,d in product(range(2), repeat=4):
        psi = Q(int(a == c and b == d)+int(a == d and b == c), 6)
        def sym(i,j,k,l):
            return Q(int((i,j)==(k,l))+int((j,i)==(k,l)), 2)
        assert psi == sum(sym(a,b,k,l)*sym(c,d,k,l)
                          for k,l in product(range(2), repeat=2))/3
    # Squared scalar weights on the three real Kraus matrices.
    ops = ((Q(2,3), ((1,0),(0,0))),
           (Q(2,3), ((0,0),(0,1))),
           (Q(1,3), ((0,1),(1,0))))
    for a,b,c,d in product(range(2), repeat=4):
        actual = sum(w*K[a][c]*K[b][d] for w,K in ops)
        expected = Q(int(a == b and c == d)+int(a == d and b == c), 3)
        assert actual == expected
    for i,j in product(range(2), repeat=2):
        assert sum(w*K[a][i]*K[a][j] for w,K in ops for a in range(2)) == int(i == j)
    print("Accepted-fidelity form checked on 16 pairs. Optimal transpose: 2/3")


def packets():
    # cos(2 arg z) as a + b/sqrt(5). Use Chebyshev recurrence to
    # find its first positive multiple giving a real cyclic product.
    one = (1, 0)
    for p, period, count in ((3, 2, 4), (5, 10, 160)):
        xs = label_list(p)
        tests = 0
        for x,y,z in combinations(xs,3):
            dots = [dot_label(i,j,p,1) for i,j in ((x,y),(y,z),(z,x))]
            if (-1,0) in dots:
                continue
            if p == 3:
                cosine = (-1, 0)
            else:
                sign = 1 if sum(b < 0 for a,b in dots) < 2 else -1
                cosine = Q(1,4), Q(sign*5,4)
            prod = one
            for t in dots:
                prod = mul(prod,total((one,t)))
            v = total([one]+dots)
            # (1+a+b+c)^2 = (1+cos(2 arg z)) (1+a)(1+b)(1+c)
            assert mul(v,v) == mul(total((one,cosine)),prod)
            old,cur = one,cosine
            for m in range(1,2*period+1):
                assert (cur == one) == (m%period == 0)
                old,cur = cur,total((mul((2,0),mul(cosine,cur)),mul((-1,0),old)))
            tests += 1
        assert tests == count and len(xs)-2 == period
        print(len(xs), "rays,", tests, "nonorthogonal triangles, packet period", period)


if __name__ == '__main__':
    verify(3, 1)
    verify(5, 1)
    verify(5, -1)
    cube()
    fidelity()
    packets()
