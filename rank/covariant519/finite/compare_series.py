"""Compare the forward series to the backward row recursion over a Laurent ring."""

from collections import defaultdict
from jetmatrix import build
from raw import full, restrict

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def canonical(f):
    # Eliminate d3 = 1 / (d1*d2) in both rings before comparison.
    terms = defaultdict(int)
    for (a, b, c, i, j, k), v in f.terms():
        terms[a - c, b - c, i, j, k] += int(v)
    return {m: v for m, v in terms.items() if v}


forward = build()
backward = restrict(full(3))
assert len(forward) == len(backward) == 26
for i, (row, comparison) in enumerate(zip(forward, backward)):
    assert len(row) == len(comparison) == 14
    for j, (f, g) in enumerate(zip(row, comparison)):
        assert canonical(f) == canonical(g), (i, j)
print("All 364 symbolic entries agree before specialization and row scaling.")
