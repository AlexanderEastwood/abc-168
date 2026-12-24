"""Finite ABC permutations, displacement ranks and the cone. Standard library."""
from collections import Counter, deque
from itertools import product


if not __debug__:
    raise SystemExit("Use Python without -O.")


ABC = {'A': (1, 0, 2, 1), 'B': (0, 1, 1, 2), 'C': (0, 1, -1, 2)}
I = (1, 0, 0, 1)


def mv(g, v, n):
    a, b, c, d = g
    x, y = v
    return (a*x+b*y) % n, (c*x+d*y) % n


def mul(g, h, n):
    a,b,c,d = g
    e,f,u,v = h
    return tuple(x % n for x in (a*e+b*u, a*f+b*v, c*e+d*u, c*f+d*v))


def signed(v, n):
    return min(tuple(x % n for x in v), tuple(-x % n for x in v))


def mixed(v, p):
    n = p*p
    x, y = v
    if x % p:
        direction = (0, y*pow(x, -1, n) % n)
    else:
        direction = (1, x*pow(y, -1, n) % n)
    return signed(v, p), direction


def null_matrix(v, p):
    x,y = v
    return (x*y % p, -x*x % p, y*y % p, -x*y % p)


def frames(p):
    n = p*p
    seed = ((1, 3), (1, 5))
    todo = deque([seed])
    seen = {seed}
    while todo:
        z = todo.popleft()
        for g in ABC.values():
            w = tuple(signed(mv(g, v, n), n) for v in z)
            if w not in seen:
                seen.add(w)
                todo.append(w)
    grouped = Counter(tuple(signed(v, p) for v in z) for z in seen)
    assert len(grouped) == p*(p*p-1)//2 and set(grouped.values()) == {p**3}
    return len(seen)


def check(p):
    n = p*p
    full = {signed(v, n) for v in product(range(n), repeat=2)
            if any(t % p for t in v)}
    reps = {mixed(v,p):v for v in full}
    assert len(reps) == p*(p*p-1)//2
    assert len(full) == p*len(reps)
    for g in ABC.values():
        det = g[0]*g[3]-g[1]*g[2]
        for v in {s for s, _ in reps}:
            # L(F(gv))g = det(g) g L(F(v)) for every branch, including B.
            lhs = mul(null_matrix(mv(g,v,p), p), g, p)
            rhs = mul(g, null_matrix(v,p), p)
            assert lhs == tuple(det*x % p for x in rhs)

    start = [(1,3), (1,5), (1,7), (1,9)]
    simple, richer = [set() for _ in start], [set() for _ in start]
    fixed_counts = Counter()
    for a,b,c in product(range(p),repeat=3):
        g = (1+p*a, p*b, p*c, (1-p*a) % n)
        images = [mv(g,v,n) for v in start]
        for i in range(len(start)):
            simple[i].add(tuple(mixed(v,p) for v in images[:i+1]))
            richer[i].add(tuple(signed(v,n) for v in images[:i+1]))
        if (a,b,c) == (0,0,0):
            continue
        fixed = sum(mixed(mv(g,v,n),p) == label for label,v in reps.items())
        fixed_counts[fixed] += 1
        q = (a*a+b*c) % p
        roots = sum((x*x-q) % p == 0 for x in range(p))
        assert fixed == roots*p*(p-1)//2
        assert (q == 0) == any(signed(mv(g,v,n),n) == v for v in full)
    assert [len(o) for o in simple] == [p,p*p,p**3,p**3]
    assert [len(o) for o in richer] == [p*p,p**3,p**3,p**3]
    assert fixed_counts[p*(p-1)//2] == p*p-1
    print("p =", p, "mixed", len(reps), "fixed counts", sorted(fixed_counts.items()),
          "full joint frames", frames(p))


def words():
    moves = []
    for w in ("A"*7, "C"*7, "AC"*4):
        g = I
        for ch in w:
            g = mul(ABC[ch], g, 49)
        moves.append(g)
    assert moves == [(1,0,14,1), (43,7,42,8), (48,7,21,48)]
    assert all(mul(g,h,49) == mul(h,g,49) for g,h in product(moves,repeat=2))
    orbit = {I}
    for g in moves:
        powers = [I]
        for _ in range(6):
            powers.append(mul(g,powers[-1],49))
        assert signed(mul(g,powers[-1],49),49) == I
        orbit = {mul(t,s,49) for t in orbit for s in powers}
    assert len({signed(g,49) for g in orbit}) == 343
    assert len({tuple(mixed(mv(g,(1,t),49),7) for t in (3,5,7)) for g in orbit}) == 343
    assert len({tuple(signed(mv(g,(1,t),49),49) for t in (3,5)) for g in orbit}) == 343
    print("A^7, C^7, (AC)^4 give 343 translations in both actions.")


if __name__ == "__main__":
    words()
    for prime in (3,5,7):
        check(prime)
