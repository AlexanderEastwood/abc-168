"""Check the saved multipliers without running either elimination."""

from pathlib import Path
import json
from bound import a, b, c, x, y, z, ring, W0, positive
import sympy as sp

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def read(rows):
    # Entries give integer coefficient and exponents of A,B,X,Y,Z.
    return ring.from_dict({(i, j, 0, l, m, n): v for v, i, j, l, m, n in rows})


data = json.loads(Path(__file__).with_name("identity.json").read_text())
H = read(data["residual"])
terms = {int(i): read(v) for i, v in data["multipliers"].items()}
assert len(terms) == 10 and len(H) == 71 and H.total_degree() == 17
V = a * a * b + a * a + a * b * b - 6 * a * b + a + b * b + b
D = a**3 * b**4 * (a + b + 1) * (b - 1) ** 2 * (a - 1) ** 2 * (a - b) ** 2 * V**2
assert sum(f * W0[j] for j, f in terms.items()) == -positive * D * H
print("Expanded multiplier identity passed without the elimination search.")
# Second computer algebra library for both eliminants.
A, B = sp.symbols("A B")
assert all(not any(k[2:]) for k, v in H.terms())
h = sum(int(v) * A ** k[0] * B ** k[1] for k, v in H.terms())
h23 = sum(int(v) * A ** k[0] * B ** (17 - k[0] - k[1]) for k, v in H.terms())
h12 = h.xreplace({A: B, B: A})
r = sp.gcd(sp.resultant(h, h23, A), sp.resultant(h, h12, A))
assert sp.Poly(r, B).monic() == sp.Poly(B**49 * (B - 1) ** 36, B).monic()
print("SymPy confirms the normalized resultant gcd.")
