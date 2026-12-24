"""Exact ABC preparation audit, standard library Python 3.9+."""
from itertools import product
from collections import Counter


# Integral group ring of C7. At a primitive root, a difference vanishes
# precisely when all seven coefficients agree.
def z(n):
    return tuple(int(i == n % 7) for i in range(7))


def add(*terms):
    return tuple(map(sum, zip(*terms)))


def scale(n, a):
    return tuple(n*x for x in a)


def bar(a):
    return a[:1]+a[:0:-1]


def mul(a, b):
    return tuple(sum(a[j]*b[i-j] for j in range(7)) for i in range(7))


def eq(a, b):
    return len(set(add(a, scale(-1, b)))) == 1


def D(n, v):
    return [mul(z(4*n*i*i), a) for i, a in enumerate(v, 1)]


def F(v, sign=1):
    return [add(*(mul(add(z(sign*i*j), scale(-1, z(-sign*i*j))), a)
                  for j, a in enumerate(v, 1))) for i in range(1, 4)]


def gate(g, v):
    if g == 1:
        v = list(map(bar, v))
    if g:
        v = F(v)
    return F(D(-2, F(v, -1)))


def pair(u, v):
    return min((u % 7, v % 7), (-u % 7, -v % 7))


def move(g, u, v):
    return [(u, 2*u+v), (v, u+2*v), (v, 2*v-u)][g]


def ray(u, v):
    k = pow(v or u, -1, 7)
    basis = [scale(int(i == min(k, 7-k)), z(0)) for i in range(1, 4)]
    return D(u*k, F(basis)) if v else basis


def inner(a, b):
    return add(*(mul(bar(x), y) for x, y in zip(a, b)))


def rank29(rows):
    m = [[sum(n*16**i for i, n in enumerate(a)) % 29 for a in row]
         for row in rows]
    assert pow(16, 7, 29) == 1
    r = 0
    for j in range(len(m)):
        for i in range(r, len(m)):
            if m[i][j]:
                m[r], m[i] = m[i], m[r]
                break
        else:
            continue
        for i in range(r+1, len(m)):
            m[i] = [(m[r][j]*x-m[i][j]*y) % 29 for x, y in zip(m[i], m[r])]
        r += 1
    return r


def line49(u, v):
    c = pow(u if u % 7 else v, -1, 49)
    return u*c % 49, v*c % 49


def real_five():
    lines = [(1, i) for i in range(5)]+[(0, 1)]

    def chi(n):
        return (0, 1, -1, -1, 1)[n % 5]

    def det(x, y):
        return x[0]*y[1]-x[1]*y[0]

    def signed_image(g, x):
        u, v = move(g, *x)
        a = u if u % 5 else v
        t = pow(a, -1, 5)
        return chi(a), (t*u % 5, t*v % 5)

    for x, y in product(lines, repeat=2):
        assert sum(chi(det(x, z)*det(z, y)) for z in lines) == 5*(x == y)
        for g in range(3):
            a, u = signed_image(g, x)
            b, v = signed_image(g, y)
            assert u in lines and v in lines
            assert a*b*chi(det(u, v)) == chi(det(x, y))
    print("Real target at 5: C^2 = 5I and all three signed Gram symmetries")


def main():
    real_five()
    queue = [(1, 0)]
    seen = set()
    for u, v in queue:
        key = pair(u, v), line49(u, v)
        if key not in seen:
            seen.add(key)
            for g in range(3):
                a, b = move(g, u, v)
                queue.append((a % 49, b % 49))
    counts = Counter(x for x, line in seen)
    assert len(counts) == 24 and set(counts.values()) == {7}
    print("ABC orbit:", len(seen), "records, 24 base labels with multiplicity 7")
    word = "AABBACCCABAAAACBBBCCCCBB"
    assert all(word.count(g) == 8 for g in "ABC")
    u, v = 1, 3
    visited = set()
    for step, g in enumerate(word*7):
        visited.add((pair(u, v), line49(u, v)))
        u, v = move("ABC".index(g), u, v)
        u, v = u % 49, v % 49
        if step == 23:
            assert len({x for x, y in visited}) == 24
            assert pair(u, v) == (1, 3) and line49(u, v) == (1, 10)
    assert visited == seen and (pair(u, v), line49(u, v)) == ((1, 3), (1, 3))
    print("Balanced 24-step preparation cycle, 7 repeats visit 168 records")
    rays = {x: ray(*x) for x in counts}
    for x, v in rays.items():
        assert eq(inner(v, v), scale(7 if x[1] else 1, z(0)))
        for g in range(3):
            a, b = gate(g, v), rays[pair(*move(g, *x))]
            assert not eq(inner(a, a), z(0))
            for i, j in product(range(3), repeat=2):
                assert eq(mul(a[i], b[j]), mul(a[j], b[i]))
    print("72 exact ray transitions including conjugation for B")
    for i, j, k, l in product(range(3), repeat=4):
        s = add(*(scale(1 if x[1] else 49,
                        mul(mul(v[i], v[j]), bar(mul(v[k], v[l]))))
                  for x, v in rays.items()))
        assert eq(s, scale(98*((i == k and j == l)+(i == l and j == k)), z(0)))
    print("81 exact second-moment identities")
    rows = []
    for a in rays.values():
        row = []
        for b in rays.values():
            c = inner(a, b)
            d = mul(c, bar(c))
            row.append(mul(d, d))
        rows.append(row)
    rank = rank29(rows)
    assert rank == 24
    print("Tensor projector Gram rank modulo 29:", rank)


if __name__ == "__main__":
    main()
