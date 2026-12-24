"""Exact examples of the sampling recurrence. Python 3.9 or later."""
from fractions import Fraction
from math import isqrt


def psd(s):
    a, b, c = s
    return a >= 0 and c >= 0 and a*c >= b*b


def example(p, target, gaps):
    n = 12
    s = (1, -2, 5)
    for gap in gaps:
        # These examples keep n divisible by three so every scale is integral.
        assert gap >= 0 and gap % 3 == 0
        q = p**n
        inverse_spacing = p**(gap//3)
        a, b, c = (round(t*inverse_spacing) for t in target)
        if any((t*inverse_spacing).denominator > 1 for t in target):
            a += 1
            c += 1
        assert psd((a, b, c))
        new = tuple(x + q*y for x, y in zip(s, (a, b, c)))
        assert all((x-y) % q == 0 for x, y in zip(s, new))
        n = 3*n + gap
        L, H = p**(n//3), isqrt((p**n-1)//2)
        assert L == inverse_spacing*q
        assert psd(new) and max(map(abs, new)) <= H
        err = max(abs(Fraction(x, L) - y) for x, y in zip(new, target))
        grid_err = Fraction(3, 2*inverse_spacing) if gap else 0
        assert err <= Fraction(max(map(abs, s)), L) + grid_err
        s = new
    print("p", p, "gaps", gaps, "final depth", n, "maximum entry error", f"{float(err):.3g}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    for p in (3, 7, 11):
        # Consecutive safe boxes leave no room for a nonzero difference.
        for n in range(2, 31):
            q = p**n
            assert isqrt((q-1)//2) + isqrt((p*q-1)//2) < q
        example(p, (Fraction(1), Fraction(-2), Fraction(4)), [0, 0, 0])
        example(p, (Fraction(1, 2), Fraction(1, 3), Fraction(2, 9)), [3, 6, 9, 12, 15])
