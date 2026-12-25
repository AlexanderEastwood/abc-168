"""Exact determinant witnesses for the two specified modes, zero-based indices."""

import json
from forms519 import Q, fmpq_mat, system, restrict


def pivots(N):
    R, r = N.rref()
    return [next(j for j in range(R.ncols()) if R[i, j]) for i in range(r)]


def witness(N):
    ix, jx = pivots(N.transpose()), pivots(N)
    d = fmpq_mat([[N[i, j] for j in jx] for i in ix]).det()
    assert d
    return dict(rank=len(ix), rows=ix, columns=jx, det=str(d))


def cases():
    for k, r in [((1, 2, 3), 1), ((0, 8, 0), 3)]:
        M, G, _ = system((Q(1, 2), 1, 2), k, r)
        W = witness(M)
        V = witness(G)
        X = witness(restrict(G, r2=36, c2=10))
        assert W["rank"] + V["rank"] == M.ncols() and X["rank"] == 10
        yield dict(k=k, R=r, equations=W, gauge=V, initial_gauge=X)


if __name__ == "__main__":
    print(json.dumps(list(cases()), separators=(",", ":")))
