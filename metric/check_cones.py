"""Finite check of the missing-input bound with five commuting projections.

Each station ignores the corresponding source. Project onto a simultaneous
eigenspace of cyclic five-qubit Pauli words I X Z Z X. These examples test
the operator inequality, not physical implementability by timed messages.
"""
from fractions import Fraction
from itertools import product


def check_missing():
    n = 5
    # The reference is the product of the five computational zero states. We rotate
    # the operators by rational orthogonal changes of basis instead.
    def local(ket, i, matrix):
        values = []
        for j in range(32):
            lo = j & ~(1 << i)
            row = matrix[(j >> i) & 1]
            values.append(row[0] * ket[lo] + row[1] * ket[lo + (1 << i)])
        return values

    def dot(x, y):
        return sum(a * b for a, b in zip(x, y))

    zero = [Fraction(i == 0) for i in range(32)]
    tests = 0
    for t in range(5):
        def word(ket, i):
            for offset in range(1, 5):
                r = (i + offset) % 5
                a = t + r
                c = Fraction(1 - a*a, 1 + a*a)
                s = Fraction(2*a, 1 + a*a)
                matrix = ((c, s), (s, -c)) if offset in (1, 4) else ((s, -c), (-c, -s))
                ket = local(ket, r, matrix)
            return ket

        for i, j in product(range(n), repeat=2):
            assert word(word(zero, i), j) == word(word(zero, j), i)
        for signs in product((-1, 1), repeat=n):
            phi = zero
            ps = []
            for i, sign in enumerate(signs):
                ps.append((1 + sign * word(zero, i)[0])/2)
                phi = [(a + sign*b)/2 for a, b in zip(phi, word(phi, i))]
            r = dot(phi, phi)
            assert phi[0] == r
            if r == 0:
                continue
            costs = []
            for i, p in enumerate(ps):
                w = sum(a*a for j, a in enumerate(phi) if (j >> i) & 1) / r
                assert r <= p * (1-w)
                assert phi[1 << i]**2 / r <= p * w
                costs.append((1+p)*w)
            assert 2*(1-r) <= sum(costs)
            m = sum(ps) / n
            assert r <= m*(n-2+n*m) / (n+(n-2)*m)
            tests += 1
    assert tests > 0
    assert Fraction((n-2)*8+n, n*8+n-2) == Fraction(29, 43)
    print("Nonzero five-source joint outcomes checked:", tests)
    print("Five-cycle overlap ceiling at Q = 8:", Fraction(29, 43))


if __name__ == "__main__":
    check_missing()
