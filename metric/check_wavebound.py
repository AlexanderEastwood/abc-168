"""Exact frozen response calculations, using only Python 3.9+ and the local Hessian."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

hessian = run_path(str(Path(__file__).with_name('check_nullscore.py')))['hessian']
pairs = ((0, 0), (1, 1), (2, 2), (1, 2), (2, 0), (0, 1))
basis = ((1, -1, 0, 0, 0, 0), (0, 1, -1, 0, 0, 0),
         (0, 0, 0, 1, 0, 0), (0, 0, 0, 0, 1, 0), (0, 0, 0, 0, 0, 1))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def solve(A, b):
    M = [list(map(Q, row)) + [Q(t)] for row, t in zip(A, b)]
    for j in range(len(b)):
        d = M[j][j]
        assert d > 0
        M[j] = [v/d for v in M[j]]
        for i in range(len(b)):
            if i != j:
                m = M[i][j]
                M[i] = [u-m*v for u, v in zip(M[i], M[j])]
    return [row[-1] for row in M]


def transverse(roots, kind, frame):
    v, w, n = frame
    assert all(dot(x, y) == int(i == j) for i, x in enumerate(frame)
               for j, y in enumerate(frame))
    # The vectorized Hessian already includes both halves of off-diagonal pairs.
    H = hessian(roots, kind)
    d = [roots[i]*roots[j] for i, j in pairs]
    W = [[x*y for x, y in zip(d, u)] for u in basis]
    scale = roots[1]**2 if kind == 'det' else 1
    assert roots[1]**2 == roots[0]*roots[2]
    L = [[scale*dot([dot(row, a) for row in H], b) for b in W] for a in W]
    T = [[v[i]*v[j]-w[i]*w[j] for i, j in pairs],
         [v[i]*w[j]+w[i]*v[j] for i, j in pairs]]
    rhs = [[sum(t*l*(1+(i != j)) for t, l, (i, j) in zip(m, u, pairs))
            for u in basis] for m in T]
    B = [[dot(a, solve(L, b))/2 for b in rhs] for a in rhs]
    assert B[0][1] == B[1][0]
    return B


def predicted(roots, kind, n):
    r = list(map(Q, roots))
    x = [z*z for z in r]
    if kind == 'det':
        c = Q(1)
        p = [1-x[1]/z for z in x]
    else:
        c = Q(3, 4)
        p = [2-2*sum(r)/(3*z) for z in r]
    lams = [(1-p[j]-p[k]+c*p[j]*p[k])/x[i]
            for i, (j, k) in enumerate(pairs[3:])]
    assert len(set(lams)) == 1
    return sum(z*(1-c*t)*u*u for z, t, u in zip(x, p, n))/(lams[0]*x[1]**3)


def main():
    axes = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    frames = [axes[i:]+axes[:i] for i in range(3)]
    frames += [[[Q(x, 3) for x in row] for row in
                ((2, -2, 1), (1, 2, 2), (-2, -1, 2))]]
    for a in (2, 9, 99):
        b = a+1
        r = (a*a, a*b, b*b)
        for kind in ('root', 'det'):
            responses = []
            for frame in frames:
                B = transverse(r, kind, frame)
                z = predicted(r, kind, frame[-1])
                assert B == [[z, 0], [0, z]]
                responses.append(z)
            assert (len(set(responses)) == 1) == (kind == 'det')
        for frame in frames:
            B = transverse(r, 'split', frame)
            d = (B[0][0]-B[1][1])/2
            e = B[0][1]
            assert d*d+e*e > 0
            # G^2+I has only its top right block nonzero.
            x, y = B[0][0], B[1][1]
            G = [[0, 1, x, e], [-1, 0, e, y],
                 [0, 0, 0, -1], [0, 0, 1, 0]]
            K = [[dot(row, col)+int(i == j) for j, col in enumerate(zip(*G))]
                 for i, row in enumerate(G)]
            assert K[0] == [0, 0, 2*e, -2*d]
            assert K[1] == [0, 0, -2*d, -2*e]
            assert dot(K[0], K[0]) == 4*(d*d+e*e)
            assert all(dot(row, col) == 0 for row in K for col in zip(*K))
    print("24 exact scalar compressions, three axial directions and one oblique")
    print("12 split compressions give nonzero resonant growth")
    print("Analytic slopes at isotropy: root 1/4, determinant 0")


if __name__ == '__main__':
    main()
