"""Exact arithmetic checks for spin recovery with unknown momentum."""
from fractions import Fraction as F
from itertools import product


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def check_launch():
    count = 0
    for i, j in product(range(16), range(-15, 16)):
        z, c = F(i, 16), F(j, 15)
        den = 1 + 2*z*c + z*z
        s = z*z * (1-c*c) / den
        assert den > 0 and 0 <= s <= z*z
        assert (z*z-s)*den == z*z*(c+z)**2
        c = -z
        assert z*z*(1-c*c)/(1+2*z*c+z*z) == z*z
        count += 1
    print(count, "momentum settings, boundary and disk inequality")


def check_weights():
    cases = []
    for i in range(41):
        # In the low range S is a square. In the middle 2S(1-S) is.
        root = F(i, 120)
        a2 = (1-root)/2
        c2 = 1-a2
        S = root*root
        assert a2 >= c2/2
        # Cross term 2*a*c*sqrt(S(1-S)) = root*(1-S).
        bias = (1-S)*a2 + S*c2 + root*(1-S) - a2
        assert bias == root
        cases.append((S, root, F(1), F(0)))

        t = F(3*i+40, 160)
        S = 2*t*t/(1+2*t*t)
        R2 = 2*t/(1+2*t*t)
        assert F(1, 9) <= S <= F(2, 3)
        assert R2*R2 == 2*S*(1-S)
        E = (S+2*R2)/3
        assert (1-S+2*S+2*R2)/3 - F(1, 3) == E
        p0, p = 1-S+R2-E, S+R2/2-E
        if S == F(1, 9):
            assert (E, p0, p) == (F(1, 3), 1, 0)
        if S == F(2, 3):
            assert (E, p0, p) == (F(2, 3), F(1, 3), F(1, 3))
        cases.append((S, E, p0, p))

        S = F(2, 3)+F(i, 123)
        cases.append((S, F(2, 3), F(1, 3), F(1, 3)))

    for S, E, p0, p in cases:
        assert p0+2*p == 1 and p0 >= p >= 0
        u = min(S, F(1, 2))
        lam = 1-2*u
        assert lam >= 0 and (1+lam*lam-2*lam*(1-2*S))/4 == u*(1-u)
        assert u*(1-u) <= E*E
        assert E >= min(S, F(2, 3))  # Known prior can be easier.
        for i in range(21):
            s = S*F(i, 20)
            A, B = p0+E-1+s, p+E-s
            assert A >= 0 and B >= 0
            assert A*B-s*(1-s) == (p0-p)*(S-s) >= 0
            assert 1+lam*lam-2*lam*(1-2*s) <= 4*u*(1-u)
    print(len(cases), "optimal probabilities and witness biases")
    print(21*len(cases), "Bell matrix inequalities and spin-only bounds")


def check_simplex():
    # Unit vertex vectors are used only via their Gram matrix.
    cases = 0
    for groups in range(1, 10):
        d = 2*groups
        G = [[F(1) if i == j else F(-1, d) for j in range(d+1)]
             for i in range(d+1)]
        for i, row in enumerate(G):
            assert sum(row) == 0
            for j, other in enumerate(G):
                assert dot(row, other) == F(d+1, d)*G[i][j]
        for k in range(-d, d+1):
            # A radius-d simplex contains the unit ball. Barycentric
            # coordinates of any x are (1+v_i.x)/(d+1) for unit v_i.
            x = [G[0][i]*F(k, d) for i in range(d+1)]
            weights = [(1+t)/(d+1) for t in x]
            assert sum(weights) == 1 and min(weights) >= 0
            assert all(d*dot(row, weights) == t for row, t in zip(G, x))
            cases += 1
        assert sum(F(1, d+1)*d*d for _ in G) == d*d
    print(cases, "simplex mixtures for one through nine independent controls")


def check_bit():
    cases = 0
    for k, j in product(range(1, 21), range(21)):
        t, u = F(k, 60), F(k*j, 1200)
        S, R = t*t/(1+t*t), t/(1+t*t)
        s, r = u*u/(1+u*u), u/(1+u*u)
        assert S <= F(1, 9) and R*R == S*(1-S)
        h = 2*S*S
        assert h*(1-S-h) >= S*S
        assert (R-S+s)*(R+S-s)-r*r == (1-2*S)*(S-s) >= 0
        assert ((R-S+s)*(R-s)-(r-S)**2
                == (1-S)*(S-s)-R*S+2*S*r-S*S >= 0)
        for i in range(9):
            x = F(i, 8)
            num = 1-s-2*S*x*r/R+s*(S*x/R)**2
            den = 1-S+R-S*S*x/R
            assert den > 0 and s*(1-x)/(R+S)+s*x/R+num/den <= 1
            cases += 1
    print(cases, "one-bit inverse inequalities and endpoint determinants")


def check_messages():
    count = 0
    for k in range(1, 51):
        # Specify the triangle recovery angle first to avoid radicals.
        t = F(k, 100)
        star = t*t/(1+t*t)
        R = t/(2*(1+t*t))
        assert 0 < star < F(1, 2)
        assert star*(1-star) == 4*R*R
        assert star/(R*R) == 4/(1-star)
        for i, j in product(range(-5, 6), repeat=2):
            # Three planar unit directions with pairwise product -1/2.
            # Their projections onto x sum to zero, with squared sum
            # 3*|x|^2/2. Check the equilateral construction in this frame.
            x = [R*F(v, 6) for v in (i, j, -i-j)]
            if 2*dot(x, x) > 3*R*R:
                continue
            weights = [(1+h/R)/3 for h in x]
            assert sum(weights) == 1 and min(weights) >= 0
            for a in range(3):
                row = [2*R if a == b else -R for b in range(3)]
                assert dot(weights, row) == x[a]
            # With a pre-shared fair axis, one sign suffices.
            for h in x:
                plus = (1+h/R)/2
                assert 0 <= plus <= 1
                assert (2*R*plus-2*R*(1-plus))/2 == h
            count += 1
    print(count, "three-message mixtures and shared-coin comparisons")


if __name__ == "__main__":
    check_launch()
    check_weights()
    check_simplex()
    check_bit()
    check_messages()
