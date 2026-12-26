"""Recompute appendix rows and example Hecke traces with integer arithmetic."""
from pathlib import Path
from math import gcd
from runpy import run_path

# Reuse exact polynomial checks without importing from the Python search path.
P = run_path(str(Path(__file__).resolve().parents[1] / 'proof' / 'poly24.py'))
adjacency, characteristic = P['adjacency'], P['characteristic']
check, mul, kron = P['check'], P['mul'], P['kron']


def appendix(l, m, expected):
    """Obtain all coefficients directly. Include the square level 36."""
    n = l*m
    direct = adjacency(n)
    a, _, t = characteristic(direct)
    ordinary = kron(adjacency(l), adjacency(m))
    signed = kron(adjacency(l, True), adjacency(m, True))
    P['verify_sheets'](direct, ordinary, signed, l, m)
    f, _, u = characteristic(ordinary)
    g, _, v = characteristic(signed)
    check(a == mul(f, g) and t[4] == u[4]+v[4], 'signed correction')
    check(len(ordinary) % 2 == 0, 'unequal sizes')
    proposed = f
    for _ in range(len(ordinary)//2):
        proposed = mul(proposed, (-n, 0, 1))
    check((a == proposed) == expected, 'unexpected agreement')
    print(f'n={n} vertices={len(a)-1} match={a == proposed}')
    for label, poly in [('direct', a), ('two-root rule', proposed)]:
        print(label, P['pretty'](P['factor'](poly, n)))
    print('Fourth traces', t[4], u[4]+len(ordinary)*n*n)


def trace4(rows):
    """Trace of (B B^t)^2 using intersections of neighbor sets."""
    return sum(len(x & y)**2 for x in rows for y in rows)


def base_trace4(n):
    return trace4([{i for i, t in enumerate(row) if t} for row in adjacency(n)])


def hecke(k, l, m):
    """Bipartite adjacency [0,B; B^t,0], k=2 (M4) or 3 (M6)."""
    n = l*m
    check(k in (2, 3) and gcd(k, n) == 1 and gcd(l, m) == 1, 'hypotheses')
    vertices = P['representatives'](n)
    labels = {v:i for i, v in enumerate(vertices)}

    def relabel(a, c):
        return labels[min((a, k*c % n), (-a % n, -k*c % n))]

    perm = [relabel(a, c) for a, c in vertices]
    check(sorted(perm) == list(range(len(vertices))), 'unit rescaling')
    rows = [{j for j, (b, d) in enumerate(vertices)
             if (a*d-k*b*c) % n in (1, n-1)} for a, c in vertices]
    ordinary = adjacency(n)
    for i, neighbors in enumerate(rows):
        check(neighbors == {j for j, z in enumerate(ordinary[perm[i]]) if z},
              'incidence mismatch')
    # The two diagonal blocks of the fourth power have equal traces.
    actual = 2*trace4(rows)
    proposed = 2*(base_trace4(l)*base_trace4(m) + len(vertices)//2*n*n)
    check(actual != proposed, 'expected wrong input to change the output')
    print(f'M{2*k}({n}) verified {len(vertices)**2} incidence entries.')
    print('Fourth traces, direct and using the two-root input', actual, proposed)


if __name__ == '__main__':
    for args in [(4, 5, True), (8, 3, False), (4, 9, False)]:
        appendix(*args)
    hecke(2, 9, 5)
    hecke(3, 8, 5)
