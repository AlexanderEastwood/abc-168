"""Claude's proposed arithmetic-progression test using direct four-form jets.
Q(sqrt(14)) acts on a two-dimensional rational space. Each rank doubles.
"""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "forms"))
import forms519 as f
from flint import fmpq, fmpq_mat

if not __debug__:
    raise RuntimeError("Enable assertions.")


class Pair:
    def __init__(self, a=0, b=0):
        if isinstance(a, Pair):
            self.a, self.b = a.a, a.b
        else:
            self.a, self.b = fmpq(int(a) if isinstance(a, bool) else a), fmpq(b)

    def __neg__(self):
        return Pair(-self.a, -self.b)

    def __add__(self, z):
        if isinstance(z, f.Jet):
            return NotImplemented
        z = Pair(z)
        return Pair(self.a + z.a, self.b + z.b)

    __radd__ = __add__

    def __sub__(self, z):
        return self + (-z)

    def __rsub__(self, z):
        return -self + z

    def __mul__(self, z):
        if isinstance(z, f.Jet):
            return NotImplemented
        z = Pair(z)
        return Pair(self.a * z.a + 14 * self.b * z.b, self.a * z.b + self.b * z.a)

    __rmul__ = __mul__

    def __truediv__(self, z):
        z = Pair(z)
        w = self * Pair(z.a, -z.b)
        norm = z.a * z.a - 14 * z.b * z.b
        return Pair(w.a / norm, w.b / norm)

    def __rtruediv__(self, z):
        return Pair(z) / self

    def __bool__(self):
        return bool(self.a or self.b)

    def __eq__(self, z):
        return not bool(self - z)


class Blocks:
    def __init__(self, r, c):
        self.A = fmpq_mat(2 * r, 2 * c)

    def __setitem__(self, key, v):
        i, j = [2 * k for k in key]
        v = Pair(v)
        self.A[i, j] = self.A[i + 1, j + 1] = v.a
        self.A[i, j + 1] = 14 * v.b
        self.A[i + 1, j] = v.b

    def __mul__(self, B):
        return self.A * B.A


f.Q = Pair
f.fmpq_mat = Blocks
u = Pair(0, 1) / 2
d = (2 - u, Pair(2), 2 + u)
assert d[0] * d[1] * d[2] == 1 and sum(d) == 6
print("d=(2-sqrt(14)/2,2,2+sqrt(14)/2), k=(0,1,0)")
for r in range(4):
    M, G, cols = f.system(d, (0, 1, 0), r)
    ranks = [
        M.A.rank(),
        fmpq_mat([row[72:] for row in M.A.tolist()]).rank(),
        fmpq_mat(G.A.tolist()[:72]).rank(),
    ]
    assert all(t % 2 == 0 for t in ranks)
    m, k, g = [t // 2 for t in ranks]
    assert g == 10 and m - k == [20, 24, 25, 26][r]
    print("order", r, "rank", m, "auxiliary", k, "codimension", m - k, "gauge", g)
