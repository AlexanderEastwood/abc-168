#!/usr/bin/env python3
"""Exact checks for Theorem 6.1.1 and Corollary 6.2.3, Python 3.9+.

Source https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=109
See PDF pp. 109–112, printed pp. 107–110. Run python3 -IB -S mixing.py.

The stated tolerance criterion is Euclidean distance < delta. The
displayed delta <= C^t runs in the wrong direction for a guarantee.
We test the substantive Euclidean and coordinate bounds by C^t itself,
where C = 1/3 at both levels. For convergents we take b_1,...,b_t
independent and uniform modulo n, using exactly t matrices as displayed
in Definition 6.2.1. No probability law is inferred from the notation.
"""
from collections import defaultdict
from fractions import Fraction
from math import gcd


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def rep(a, b, n):
    return min((a % n, b % n), (-a % n, -b % n))


def graph(n):
    vertices = sorted({rep(a, b, n) for a in range(n) for b in range(n)
                       if gcd(a, b, n) == 1})
    adj = [[i for i, (c, d) in enumerate(vertices) if (a*d-b*c) % n in (1, n-1)]
           for a, b in vertices]
    check(all(len(row) == n for row in adj), "degree")
    return {v: i for i, v in enumerate(vertices)}, adj


def convergents(n, index, adj, limit):
    """Multiply matrices on the right. State stores columns (a,b), (c,d)."""
    transitions = {}
    counts = {(1, 0, 0, 1): 1}
    for _ in range(limit):
        nxt = defaultdict(int)
        for state, weight in counts.items():
            if state not in transitions:
                a, b, c, d = state
                check((a*d-b*c) % n == 1, "determinant")
                # [u,v] [[k,-1],[1,0]] = [k*u+v,-u]
                children = [((k*a+c) % n, (k*b+d) % n, -a % n, -b % n)
                            for k in range(n)]
                endpoints = sorted(index[rep(i, j, n)] for i, j, _, _ in children)
                check(endpoints == adj[index[rep(a, b, n)]], "digit bijection")
                transitions[state] = children
            for child in transitions[state]:
                nxt[child] += weight
        counts = nxt
        marginal = [0]*len(index)
        for (i, j, _, _), weight in counts.items():
            marginal[index[rep(i, j, n)]] += weight
        yield marginal


def audit(n, limit, expected):
    index, adj = graph(n)
    N = len(index)
    base = index[(1, 0)]
    walks = [[int(i == j) for j in range(N)] for i in range(N)]
    norms = {}
    first_l2 = first_max = first_extra = None
    for t, marginal in enumerate(convergents(n, index, adj, limit), 1):
        walks = [[sum(map(row.__getitem__, neighbors)) for neighbors in adj]
                 for row in walks]
        check(walks[base] == marginal, "matrix product vs adjacency")
        total = n**t
        den = N*total
        template = sorted(marginal)
        # Equal multisets suffice for all permutation-invariant norms.
        for i, row in enumerate(walks):
            check(sum(row) == total and sorted(row) == template, "all starts")
            check(row[i] == marginal[base], "diagonal")
        errors = [N*x-total for x in marginal]
        peak = Fraction(max(map(abs, errors)), den)
        norms[t] = Fraction(sum(e*e for e in errors), den**2)
        # At n=15,21, also test the candidate corrected C=1/sqrt(n/3).
        check(peak**2 <= norms[t] <= Fraction(N-1, N*(n//3)**t), "corrected bound")
        if t % 2 == 0:
            # Symmetry gives p_{2k}(x,x)-1/N = ||p_k(x,.)-u||_2^2.
            check(Fraction(errors[base], den) == norms[t//2] == peak, "return")
        if first_l2 is None and norms[t]*9**t > 1:
            first_l2 = t
        if first_max is None and peak*3**t > 1:
            check(errors[base] > 0 and peak == Fraction(errors[base], den), "peak")
            first_max = t
            witness = marginal[base], peak
        if first_extra is None and peak*3**(t-1) > 1:
            check(peak == Fraction(errors[base], den), "extra digit return")
            first_extra = t
            extra_error = peak
    check((N, first_l2, first_max, witness[0]) == expected, "witness changed")
    check(first_max == 2*first_l2 and first_extra is not None, "times")
    k, t = first_l2, first_max
    count, err = witness
    print(f"n={n}, N={N}, all {N} starts x {N} endpoints, t=1..{limit}")
    print(f"  All {limit} digit-product marginals from infinity match the walk.")
    print(f"  First strict Euclidean violation at t={k}.")
    print(f"  First strict maximum-coordinate violation at t={t}.")
    print(f"  Returns at t={t} from each start = {count} out of {n**t}.")
    print(f"  ||p_{k}-u||_2^2 = p_{t}(x,x)-1/{N} = {err} > 1/{3**t} = 3^-{t}.")
    print(f"  Even allowing one extra digit, return error at t={first_extra}")
    print(f"  is {extra_error} > 1/{3**(first_extra-1)} = 3^-{first_extra-1}.")
    if n == 15:
        tolerance = Fraction(45, 10000)
        check(norms[6] == Fraction(1135660091, 276792187500000), "six-step norm")
        check(Fraction(1, 3**5) < tolerance, "predicted rate at step five")
        check(min(t for t, a in norms.items() if a < tolerance**2) == 6, "mixing time")
        print("  Euclidean tolerance 0.0045 first reached at step 6.")
        print(f"  Squared Euclidean error at step 6 = {norms[6]}.")
    print(f"  Checked ||p_t-u||_2^2 <= (1-1/{N})/{n//3}^t throughout.")


if __name__ == "__main__":
    audit(15, 14, (96, 5, 10, 6018996435))
    audit(21, 30, (192, 10, 20, 1449054403368824605098417))
    print("PASS")
