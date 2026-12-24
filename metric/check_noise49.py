"""Check all indivisible invariants for two modes at 49 stations."""
from pathlib import Path
import runpy
from math import isqrt

if not __debug__:
    raise RuntimeError("Use ordinary Python so the assertions run.")

data = runpy.run_path(str(Path(__file__).with_name("check_orbit49.py")))
prime = data['P']
assert all(prime % d for d in range(2, isqrt(prime)+1))
assert data['ROOT']**2 % prime == 2


def indivisible(a, b):
    """Negative a means copies of the conjugate of the first mode."""
    s = -1 if a < 0 else 1
    for x in range(abs(a)+1):
        for y in range(b+1):
            if 0 < x+y < abs(a)+b and (s*x+6*y) % 49 == 0:
                return False
    return True


def main():
    terms = []
    for a in range(-49, 50):
        for b in range(50-abs(a)):
            if (b, a) <= (0, 0) or (a+6*b) % 49:
                continue
            if indivisible(a, b):
                terms.append((3*abs(a)+17*b, a, b))
    assert len(terms) == 16
    weights = [6, 34]
    for W, a, b in sorted(terms):
        assert W not in weights
        weights.append(W)
        if a*b:
            det = data["determinant"](((1, a), (2, b)))
            print((a, b), "weight", W, "nonzero determinant mod", prime, det)
        else:
            assert a+b == 49
    assert len(weights) == 18
    assert 17*49-2 == 831
    print("Distinct weights:", sorted(weights))
    print("Noise exponent 1/49, precision factor", 2**49)


if __name__ == "__main__":
    main()
