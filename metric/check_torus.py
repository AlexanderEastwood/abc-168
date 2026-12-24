"""Exact local algebra and global winding tests for the Hopf torus family."""
from fractions import Fraction as F
from itertools import product
from math import isqrt

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def transpose(A):
    return list(zip(*A))


def multiply(*matrices):
    A = matrices[0]
    for B in matrices[1:]:
        A = [[sum(x*y for x, y in zip(r, c)) for c in transpose(B)] for r in A]
    return A


def diag(a, b):
    return [[a, 0], [0, b]]


def area(u, v):
    return u[0]*v[1]-u[1]*v[0]


def inner(A, B):
    return sum(x*y for r, s in zip(A, B) for x, y in zip(r, s))


def local_algebra():
    # S is diagonal in the chosen oriented basis. Each beta is one normal component.
    for c, s in [(F(1), F(0)), (F(0), F(1)), (F(3, 5), F(4, 5))]:
        R = [[c, -s], [s, c]]
        assert multiply(transpose(R), R) == diag(1, 1)
        assert area(*R) == 1
        for u, v, w in product((-2, 0, 1), repeat=3):
            beta = [[u, v], [v, w]]
            rotated = multiply(beta, R)
            assert rotated[1][0]-rotated[0][1] == s*(u+w)
            if u+w:
                continue
            for a, b in [(1, 3), (-1, 2), (4, 0), (2, 2)]:
                sigma, gamma = 3, 5
                wa = a*(sigma+gamma*(a+b))-gamma*a*a
                wb = b*(sigma+gamma*(a+b))-gamma*b*b
                assert (wa, wb) == (sigma*a+gamma*a*b, sigma*b+gamma*a*b)
                assert inner(beta, diag(wa, wb)) == sigma*(a-b)*u
                assert inner(rotated, diag(wa, wb)) == sigma*(a-b)*(c*u+s*v)
    print("Local area, torsion and normal field tests passed")


def ricci(g, dg, ddg):
    # Diagonal metric with dependence on coordinate zero only.
    # The first slot of G is the raised index. dG differentiates in coordinate zero.
    r = range(4)
    G, dG = {}, {}
    for a, i, j in product(r, repeat=3):
        scale = (i == 0 and a == j) + (j == 0 and a == i)
        sub = int(a == 0 and i == j)
        G[a, i, j] = (scale*dg[a]-sub*dg[i])/(2*g[a])
        dG[a, i, j] = ((scale*ddg[a]-sub*ddg[i])/(2*g[a])
                       - G[a, i, j]*dg[a]/g[a])
    Ric = {}
    for i, j in product(r, repeat=2):
        value = dG[0, i, j]
        if j == 0:
            value -= sum(dG[a, i, a] for a in r)
        value += sum(G[a, a, k]*G[k, i, j]-G[a, j, k]*G[k, i, a]
                     for a, k in product(r, repeat=2))
        Ric[i, j] = value/g[i]
    return Ric


def spacetime():
    count = 0
    for k, sigma, gamma, mu, a in product((F(1), F(4, 7)), (F(1), F(5, 6)),
                                         (F(1), F(2, 5)), (-1, 0, 2),
                                         (F(2), F(3), F(9, 2))):
        f = k*sigma+mu/a-k*gamma/(2*a*a)
        if f <= 0:
            continue
        df = -mu/a**2+k*gamma/a**3
        ddf = 2*mu/a**3-3*k*gamma/a**4
        g = [-1/f, a*a, a*a, f]
        dg = [df/f**2, 2*a, 2*a, df]
        ddg = [ddf/f**2-2*df**2/f**3, F(2), F(2), ddf]
        values = ricci(g, dg, ddg)
        q = [F(0), 1/a**2, 1/a**2, F(0)]
        T = sum(q)
        intensity = (T*T-sum(x*x for x in q))/2
        assert intensity == 1/a**4
        for i, j in product(range(4), repeat=2):
            rhs = k*((sigma+gamma*T)*q[i]-gamma*q[i]**2-gamma*intensity/2)
            assert values[i, j] == (rhs if i == j else 0)
        count += 1
    assert count > 50
    print("Direct Christoffel-to-Ricci checks:", count)


def count_labelled(D):
    # Independent product over the prime divisors of D.
    L, p = 1, 2
    while D > 1:
        e = 0
        while D % p == 0:
            D //= p
            e += 1
        if p % 4 == 1:
            L *= 2*e+1
        p += 1
    return L


def windings(D):
    for x in range(-D, D+1):
        n = D*D-x*x
        y = isqrt(n)
        if y*y == n:
            for z in {y, -y}:
                yield x, z


def compact():
    periods = list(range(1, 301))+[625, 3125, 15625]
    examples = {5, 7, 49, 65, 15625}
    for D in periods:
        labelled = set()
        unlabelled = set()
        for x, y in windings(D):
            R = [[F(x, D), -F(y, D)], [F(y, D), F(x, D)]]
            J = diag(1, -1)
            # The normal coupling in the connection transforms by R inverse.
            assert multiply(J, R) == multiply(transpose(R), J)
            assert multiply(transpose(R), R) == diag(1, 1)
            shape = multiply(transpose(R), J, R)
            label = (shape[0][0], shape[0][1])
            labelled.add(min(label, tuple(-z for z in label)))
            unlabelled.add(tuple(sorted((abs(x), abs(y)))))
            for M in (2, 3):
                u, v = (x, y), (-M*y, M*x)
                assert area(u, v) == M*D*D
                # Parity on a basis suffices since signs are characters.
                for (j, k), length in [(u, D), (v, M*D)]:
                    assert j*j+k*k == length**2
                    assert (j+k-length) % 2 == 0
        L = count_labelled(D)
        assert len(labelled) == L and 2*len(unlabelled) == L+1
        if D in examples:
            print("Period %d: %d labelled, %d with relabelling" %
                  (D, L, len(unlabelled)))
    print("Spin signs, connection rotation and class counts:", len(periods), "periods")


if __name__ == '__main__':
    local_algebra()
    spacetime()
    compact()
    print("PASS")
