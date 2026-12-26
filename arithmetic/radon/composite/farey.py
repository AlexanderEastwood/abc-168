"""Check the determinant graph at level 24. Standard Python 3.9+."""
from math import gcd


def rank(rows):
    """Exact rational elimination using integer row operations."""
    pivot = {}
    for vector in rows:
        row = dict(vector)
        while row:
            j = min(row)
            if j not in pivot:
                pivot[j] = row
                break
            other = pivot[j]
            a, b = row[j], other[j]
            g = gcd(a, b)
            a, b = a//g, b//g
            if b != 1:
                row = {i: b*v for i, v in row.items()}
            for i, v in other.items():
                c = row.get(i, 0) - a*v
                if c:
                    row[i] = c
                else:
                    row.pop(i, None)
            g = gcd(*row.values())
            if g > 1:
                row = {i: v//g for i, v in row.items()}
    return len(pivot)


def vertices(n):
    return [(x, y) for x in range(n) for y in range(n)
            if gcd(x, y, n) == 1 and (x, y) <= (-x % n, -y % n)]


def graphs(n):
    """Even and odd parts of det=1 on oriented primitive pairs, n>2."""
    assert n > 2
    pairs = vertices(n)
    positive, negative = [], []
    for x, y in pairs:
        row = {}
        for i, (u, v) in enumerate(pairs):
            d = (x*v-y*u) % n
            if d in (1, n-1):
                row[i] = 1 if d == 1 else -1
        positive.append(dict.fromkeys(row, 1))
        negative.append(row)
    assert all(len(row) == n for row in positive)
    assert all(negative[j][i] == -a for i, row in enumerate(negative)
               for j, a in row.items())
    return positive, negative


def check(l, m):
    rows_l, odd_l = graphs(l)
    rows_m, odd_m = graphs(m)
    rows, _ = graphs(l*m)
    product = rank(rows_l) * rank(rows_m)
    predicted = product + len(rows)//2
    parity = product + rank(odd_l)*rank(odd_m)
    observed = rank(rows)
    assert parity == observed
    print(f"{l}x{m} vertices={len(rows)} product={product} "
          f"odd={rank(odd_l)}x{rank(odd_m)} stated={predicted} observed={observed}")
    return predicted, observed


def common_neighbors(v, w, n):
    def neighbors(a, b):
        return {(x, y) for x, y in vertices(n) if (a*y-b*x) % n in (1, n-1)}
    return len(neighbors(*v) & neighbors(*w))


def main():
    if not __debug__:
        raise SystemExit("Please enable Python assertions.")
    for l, m in [(4, 3), (3, 5), (4, 5)]:
        published, actual = check(l, m)
        assert published == actual
    assert check(8, 3) == (156, 132)
    left = common_neighbors((1, 0), (1, 12), 24)
    right = common_neighbors((17, 0), (1, 12), 24)
    assert (left, right) == (12, 0)
    print("Common neighbors at 24 for the proposed paired rows:", left, right)
    print("PASS")


if __name__ == "__main__":
    main()
