"""Check the explicit axial vector in the manuscript."""

from raw import a, b, c, z, Z, full, restrict, mv, norm

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
W = [[f.subs({3: 0, 4: 0}) for f in row] for row in restrict(full(3))]
A, B = a * a * b, a * b * b  # a/c, b/c using abc=1
U, H = 2 * A * B - A - B, B * (A * B - 1)
T = (A * B - 1) ** 2 * z**2 + 4 * (A - 1) ** 2 * (B - 1) ** 2
# Remaining columns in raw.restrict order.
v = [
    Z,
    Z,
    Z,
    U,
    Z,
    Z,
    -z * H,
    Z,
    a * (U + (1 + z**2) * H),
    Z,
    Z,
    b * ((2 - B) * U + (z**2 - 1) * H),
    Z,
    (b + c) * U,
]
assert mv(W, v) == [Z] * 21 + [norm(2 * b * z * T)] + [Z] * 4
print("All 26 rows checked. Only zero-based row 21 survives, equal to 2 b z T.")
