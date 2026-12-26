"""Generate and verify a 168-reading basis at side 24, lag one.

Run with --relations to print all decoding coefficients. Each row is
a displacement kernel followed by a label that tracks row operations.
Integer elimination is exact. Only the final readout uses fractions.
"""
from fractions import Fraction
from math import gcd
from sys import argv

N = 24
pixels = [(x, y) for x in range(N) for y in range(N)]
normals = [(a, b) for a, b in pixels if gcd(a, b, N) == 1
           and (a, b) < (-a % N, -b % N)]


def kernel(v):
    a, b = v
    lookup = {0: 2, 1: -1, N-1: -1}
    d = [(a*x+b*y) % N for x, y in pixels]
    return {i: lookup[t] for i, t in enumerate(d) if t in lookup}


def basis():
    q = N*N
    pivots, rules = {}, {}
    for i, v in enumerate(normals):
        row = kernel(v)
        row[q+i] = 1
        while (j := min(row)) < q:
            if j not in pivots:
                pivots[j] = row
                break
            other = pivots[j]
            a, b = row[j], other[j]
            new = {k: b*row.get(k, 0) - a*other.get(k, 0)
                   for k in row.keys() | other.keys()}
            divisor = gcd(*new.values())
            row = {k: t//divisor for k, t in new.items() if t}
        else:
            coeff = row.pop(q+i)
            rules[v] = {normals[k-q]: Fraction(-t, coeff) for k, t in sorted(row.items())}
    return [v for v in normals if v not in rules], rules


def energy(image, v):
    a, b = v
    bins = [0]*N
    for x, y in pixels:
        bins[(a*x+b*y) % N] += image[x, y]
    return sum((bins[i]-bins[i-1])**2 for i in range(N))


def verify():
    keep, rules = basis()
    assert len(normals) == 192 and len(keep) == 168 and len(rules) == 24
    data = {v: kernel(v) for v in normals}
    assert len({tuple(d.items()) for d in data.values()}) == 192
    for v, rule in rules.items():
        assert rule.keys() <= set(keep)
        for i in range(N*N):
            assert data[v].get(i, 0) == sum(c*data[w].get(i, 0) for w, c in rule.items())
    for pattern in (lambda x, y: int((x*x+5*y) % 7 < 3),
                    lambda x, y: (37*x*y+13*x-5*y*y) % 251-125):
        image = {(x, y): pattern(x, y) for x, y in pixels}
        readings = {w: energy(image, w) for w in keep}
        for v, rule in rules.items():
            assert energy(image, v) == sum(c*readings[w] for w, c in rule.items())
    print("Checked 24 omitted kernels on all 576 displacements and two images.")
    print("Counts:", len(normals), "distinct,", len(keep), "kept,", len(rules), "omitted")
    print("Terms per rule:", sorted(set(map(len, rules.values()))))
    print("Coefficients:", sorted({str(c) for rule in rules.values() for c in rule.values()}))
    if '--relations' in argv:
        for v, rule in rules.items():
            print(v, "=", " + ".join(f"({c})*{w}" for w, c in rule.items()))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Please enable Python assertions.")
    verify()
