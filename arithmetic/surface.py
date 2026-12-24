"""Exact finite checks for triangle records and Farey triangulations. Standard library."""
from itertools import combinations, product
from collections import Counter
from math import gcd


def moves(x):
    a, b = x
    return (a, 2*a + b), (b, a+2*b), (b, 2*b-a)


def mul(x, a, q):
    return tuple(a*j % q for j in x)


def det(x, y, q):
    return (x[0]*y[1]-x[1]*y[0]) % q


def record(x, q, m):
    # q = p^r and m = p^s
    return min(mul(x, k, q) for j in range(q//m) for k in (1+j*m, -1-j*m))


def triple(x, q):
    a, b = x
    half = pow(2, -1, q)
    return a*b % q, (b*b-a*a)*half % q, (a*a+b*b)*half % q


def orbit(start, image):
    seen, stack = {start}, [start]
    while stack:
        for y in image(stack.pop()):
            if y not in seen:
                seen.add(y)
                stack.append(y)
    return seen


def surface(p, r, expected):
    q = p**r
    V = {record((a, b), q, q) for a, b in product(range(q), repeat=2)
         if a % p or b % p}
    assert len(V) == len({triple(x, q) for x in V})
    action = {x: tuple(record(y, q, q) for y in moves(x)) for x in V}
    root = record((1, 3), q, q)
    assert orbit(root, action.get) == V
    darts = orbit((root, action[root][0]), lambda xy: zip(action[xy[0]], action[xy[1]]))
    assert len(darts) == len(V)*q
    E = {(x, y) for x, y in darts if x < y}
    assert all((y, x) in darts for x, y in E)
    assert E == {(x, y) for x, y in combinations(sorted(V), 2)
                 if det(x, y, q) in (2, q-2)}
    neighbors = {x: set() for x in V}
    for x, y in darts:
        neighbors[x].add(y)
    faces = set()
    oriented = Counter()
    for x in V:
        ring = neighbors[x]
        assert len(ring) == q
        link = {y: ring & neighbors[y] for y in ring}
        assert orbit(next(iter(ring)), link.get) == ring
        for y, zs in link.items():
            assert len(zs) == 2
            assert zs == {record((x[0]+k*y[0], x[1]+k*y[1]), q, q)
                          for k in (-1, 1)}
            for z in zs:
                faces.add(tuple(sorted((x, y, z))))
            sign = 1 if det(x, y, q) == 2 else -1
            z = record((x[0]+sign*y[0], x[1]+sign*y[1]), q, q)
            oriented[min((x, y, z), (y, z, x), (z, x, y))] += 1
    assert len(oriented) == len(faces) and set(oriented.values()) == {3}
    chi = len(V)-len(E)+len(faces)
    counts = len(V), len(E), len(faces), 1-chi//2
    assert chi % 2 == 0 and counts == expected
    print("q =", q, "vertices, edges, faces, genus =", counts)
    return V, E, faces


def mixed(V, E, F):
    proj = {x: record(x, 49, 7) for x in V}
    U = set(proj.values())
    assert len(U) == 168 and set(Counter(proj.values()).values()) == {7}
    assert len({(triple(x, 7), record_line(x, 49)) for x in V}) == 168
    assert all((triple(x, 7), record_line(x, 49)) ==
               (triple(proj[x], 7), record_line(proj[x], 49)) for x in V)
    assert all(proj[record(y, 49, 49)] == record(z, 49, 7)
               for x in V for y, z in zip(moves(x), moves(proj[x])))
    edges = Counter(tuple(sorted((proj[x], proj[y]))) for x, y in E)
    faces = Counter(tuple(sorted(proj[x] for x in f)) for f in F)
    assert set(edges) == {(x, y) for x, y in combinations(sorted(U), 2)
                          if det(x, y, 7) in (2, 5)}
    assert set(edges.values()) == {7} and set(faces.values()) == {1}
    incidences = Counter(e for f in faces for e in combinations(f, 2))
    assert set(incidences) == set(edges) and set(incidences.values()) == {14}
    assert record((1, 3), 49, 7) != record((1, 17), 49, 7)
    print("mixed", len(U), "vertices,", len(edges), "edges,", len(faces),
          "faces, 14 faces on every edge")


def record_line(x, q):
    return min(mul(x, k, q) for k in range(q) if gcd(k, q) == 1)


def stabilizer(p, r, s):
    q, m, t = p**r, p**s, p**(r-s)
    h = (1+m)**2 % q
    phases = {pow(h, i, q) for i in range(t)}
    assert len(phases) == t and pow(h, t, q) == 1
    assert phases.isdisjoint({(-k) % q for k in phases})
    reps = set()
    group = set()
    for a, b, c in product(range(q), range(t), (1, -1)):
        # Matrix T^a D^b J^c and the corresponding monomial action on C^t.
        u = pow(1+m, b, q)
        v = c * pow(u, -1, q) % q
        group.add((u, a*v % q, 0, v))
        reps.add(tuple(((j+b) % t, a * pow(h, j, q) % q, c) for j in range(t)))
    assert len(group) == len(reps) == 2*q*t
    assert group == {(u, a, 0, c*pow(u, -1, q) % q)
                     for a, u, c in product(range(q), range(1, q, m), (1, -1))}
    print("p,s,r =", (p, s, r), "stabilizer order", len(group),
          "real tangent dimension", 2*t)


if __name__ == "__main__":
    for prime, exponent, expected_counts in [
        (3, 1, (4, 6, 4, 0)),
        (5, 1, (12, 30, 20, 0)),
        (7, 1, (24, 84, 56, 3)),
        (7, 2, (1176, 28812, 19208, 4215)),
    ]:
        data = surface(prime, exponent, expected_counts)
        if exponent == 2:
            mixed(*data)
    for args in [(3, 3, 1), (3, 3, 2), (5, 2, 1), (7, 1, 1), (7, 2, 1), (7, 2, 2)]:
        stabilizer(*args)
