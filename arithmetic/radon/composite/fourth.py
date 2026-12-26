"""A fourth-moment test for the composite Farey graph formula. Python 3.9+."""
from math import gcd


def fourth(n):
    """Enumerate common neighbors without calling any rank or spectrum routines."""
    points = [(x, y) for x in range(n) for y in range(n)
              if gcd(x, y, n) == 1 and (x, y) >= (-x % n, -y % n)]
    neighbors = [{(u, v) for u, v in points if (x*v-y*u) % n in {1, n-1}}
                 for x, y in points]
    assert all(len(neighborhood) == n for neighborhood in neighbors)
    diagonal = [sum(len(a & b)**2 for b in neighbors) for a in neighbors]
    assert len(set(diagonal)) == 1
    value = sum(diagonal)
    print(f"n={n} vertices={len(points)} diagonal={diagonal[0]} trace={value}")
    return len(points), value


def check(l, m):
    a, b = fourth(l)[1], fourth(m)[1]
    size, observed = fourth(l*m)
    predicted = a*b + (size//2)*(l*m)**2
    print(f"Trace at {l}x{m} from Theorem 1.4(ii)={predicted} observed={observed}")
    return predicted, observed


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please enable Python assertions.")
    expected, got = check(4, 3)
    assert expected == got
    expected, got = check(8, 3)
    assert expected != got
