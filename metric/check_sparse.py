"""Verify subseries, denominators and retained positions in the reference cycle."""
from math import gcd, isqrt
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"arithmetic"))
from returns import line, triple

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def step(q, h):
    return 3*q+8*h, q+3*h


q, h = 1, 0
powers = []
for _ in range(2048):
    q, h = step(q, h)
    assert q*q-8*h*h == 1
    powers.append((q, h))

for b in range(1, 257):
    e = next(i for i, (_, h) in enumerate(powers, 1) if h % b == 0)
    assert all((h % b == 0) == (i % e == 0) for i, (_, h) in enumerate(powers, 1))
    if b in (1, 2, 7, 49):
        assert e == {1: 1, 2: 2, 7: 3, 49: 21}[b]
        labels = set()
        for q, h in powers[e-1:21*e:e]:
            pair = (4*h-q, q)
            labels.add((triple(pair, 7), line(pair, 49)))
        assert len(labels) == 21//gcd(e, 21)
        print("denominator", b, "spacing", e, "positions", len(labels))

for a in range(1, 10):
    for b in range(1, 10):
        if gcd(a, b) > 1:
            continue
        found = []
        for q in range(2, 10001):
            m2, rem = divmod(a*a*(q*q-1), 8*b*b)
            if rem == 0 and isqrt(m2)**2 == m2:
                found.append((q, isqrt(m2)))
        assert found == [(q, a*h//b) for q, h in powers if q <= 10000 and h % b == 0]
print("PASS 256 moduli and direct rational rescaling checks")
