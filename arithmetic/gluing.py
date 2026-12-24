"""Finite replay of the mixed-record edge-pairing argument. Python 3.9+."""
from collections import Counter
from itertools import product

if not __debug__:
    raise SystemExit("Do not run with -O.")


def run(p, s, r):
    q, m = p**r, p**s
    U = range(1, q, m)
    neg = lambda x: (-x[0] % q, -x[1] % q)
    def scale(x, a):
        return (a*x[0] % q, a*x[1] % q)
    def full(x):
        return min(x, neg(x))
    proj = {x:min(full(scale(x, t)) for t in U)
            for x in product(range(q), repeat=2) if x[0] % p or x[1] % p}
    def dart(x, y):
        return (x, y) if x == full(x) else (neg(x), neg(y))
    def face(d):
        x, y = d
        return dart(y, ((-x[0]-y[0]) % q, (-x[1]-y[1]) % q))
    def flip(d):
        x, y = d
        return dart(scale(y, ai), scale(x, -a))

    D = q*(q*q-(q//p)**2)//2
    root = ((1, 3), (1, 5))
    # Enumerate all oriented lifted darts via the literal A and C pair actions.
    def moves(x):
        u, v = x
        return ((u, (2*u+v)%q), (v, (2*v-u)%q))
    orbit = {root}
    stack = [root]
    while stack:
        x, y = stack.pop()
        for u, v in zip(moves(x), moves(y)):
            dy = dart(u,v)
            if dy not in orbit:
                orbit.add(dy)
                stack.append(dy)
    assert len(orbit) == D
    triangles, edges = Counter(), Counter()
    Fs = {d: face(d) for d in orbit}
    for d in orbit:
        x, y = d
        z = Fs[d][1]
        assert Fs[Fs[Fs[d]]] == d
        triangles[tuple(sorted((proj[x],proj[y],proj[z])))] += 1
        edges[tuple(sorted((proj[x],proj[y])))] += 1
    assert set(triangles.values()) == {3}
    assert set(edges.values()) == {2*len(U)}
    assert len({pow(a,-2,q) for a in U}) == len(U)
    assert {a for a in U if a*a%q==1} == {1}
    print(f"p={p}, s={s}, r={r}, mixed vertices/edges/faces =",
          len(set(proj.values())),len(edges),len(triangles))
    for a in U:
        ai, c = pow(a,-1,q), pow(a,-2,q)
        Ss = {d:flip(d) for d in orbit}
        visited, origins, links = set(), {}, []
        stack = [root]
        while stack:
            d = stack.pop()
            if d in visited:
                continue
            around, neighbors, labels = [], set(), set()
            v = d
            while v != d or not around:
                assert v not in visited
                visited.add(v)
                origins[v] = len(links)
                x, y = v
                u, w = Ss[v]
                assert (proj[u],proj[w]) == (proj[y],proj[x])
                assert Ss[Ss[v]]==v
                assert proj[x] == proj[d[0]]
                assert full(x) == full(scale(d[0],pow(a,len(around),q)))
                assert proj[y] not in neighbors
                neighbors.add(proj[y])
                labels.add(full(x))
                around.append(v)
                stack.append(Ss[v])
                v = Fs[Ss[v]]
            assert len(around) == q
            assert (len(labels)==1) == (c==1)
            links.append(around)
        assert visited == orbit
        assert len(links) == D//q
        directed = Counter((origins[d],origins[Ss[d]]) for d in orbit)
        assert set(directed.values()) == {1}
        assert all(x!=y for x,y in directed)
        assert len({origins[d] for d in orbit if proj[d[0]]==proj[root[0]]})==len(U)
    print(f"  All {len(U)} twists connected, simple, degree {q}, genus {1+D//q*(q-6)//12}.")
    print("  Identity twist alone preserves full labels.")


if __name__ == '__main__':
    for t in [(3,1,2),(3,1,3),(3,2,3),(5,1,2),(7,1,2)]:
        run(*t)
