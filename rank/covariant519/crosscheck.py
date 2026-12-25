"""Compare *subspaces* of initial data from the two fresh formulations."""

import sys
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path[:0] = [str(here / "forms"), str(here / "finite")]
import forms519 as form
import raw as alg
from flint import fmpq as Q, fmpq_mat
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def full_spatial():
    rhs = [alg.blocks(s, 3) for s in [1, -1]]
    cols = []
    for l in range(36):
        g = (alg.unflat(l % 18), alg.unflat(l % 18 - 9))
        s = 1 if l < 18 else -1
        q = alg.Q(g, s)
        constraints = alg.constraints(*g, s) + [
            q[j][k] - q[k][j] for j, k in [(0, 1), (0, 2), (1, 2)]
        ]
        nil = [alg.Z] * 7
        col = constraints + nil if s == 1 else nil + constraints
        for block in rhs[int(s < 0)]:
            col.extend(s * z for z in alg.mv(block, alg.flatten(g)))
        cols.append(col)
    return alg.transpose(cols)


def evaluate(rows, d, k):
    v = d + k

    @lru_cache(None)
    def power(i, p):
        return Q(v[i]) ** p

    def evalf(f):
        return sum(
            q
            * power(0, e[0])
            * power(1, e[1])
            * power(2, e[2])
            * power(3, e[3])
            * power(4, e[4])
            * power(5, e[5])
            for e, q in f.terms()
        )

    return [[evalf(f) for f in row] for row in rows]


def compare(rows, d, k):
    w = evaluate(rows, d, k)
    ranks = []
    for R in range(4):
        M, G, cols = form.system(d, k, R)
        P = w[: 20 + 6 * R]
        reduced = fmpq_mat(P).rank()
        extended = []
        for r in P:
            vals = []
            for tag in cols[:36]:
                name, s, a, j, n = tag
                assert n == 0 and name in ("a", "e")
                ix = (0 if s == 1 else 18) + (0 if name == "a" else 9) + 3 * (a - 1) + j
                vals.append(r[ix] * (s if name == "a" else 1))
            extended.append(vals + [0] * (M.ncols() - 36))
        # Every projected form jet solves the reduced equations and
        # their dimensions coincide. This proves equality of the spaces.
        rank = M.rank()
        assert fmpq_mat(M.tolist() + extended).rank() == rank
        assert rank - form.restrict(M, c1=36).rank() == reduced
        if reduced == 26:
            assert M.ncols() - rank == G.rank()
        ranks.append(reduced)
    print("d=" + str(d), "k=" + str(k), "ranks", *ranks, "| spaces equal", flush=True)


if __name__ == "__main__":
    rows = full_spatial()
    tri = (Q(1, 2), 1, 2)
    rep = (2, 2, Q(1, 4))
    for d, k in [
        (tri, (1, 2, 3)),
        (tri, (0, 8, 0)),
        (tri, (6, 10, 9)),
        (tri, (-6, 10, -9)),
        (tri, (1, 0, -2)),
        (rep, (0, 0, 1)),
        (rep, (3, 4, 0)),
        (rep, (1, 2, 3)),
        ((Q(1, 3), 5, Q(3, 5)), (0, 0, 4)),
        ((1, 1, 1), (1, 2, 3)),
        (tri, (0, 0, 0)),
    ]:
        compare(rows, d, k)
