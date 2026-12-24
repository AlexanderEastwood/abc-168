"""Offline checks for the curved rank-five detector. Python 3.9+.

All matrix entries are small Gaussian integers. The complex data type is
used for exact integer additions and products only, well below 2**53.
For the interferometer, keep sqrt(3) formal and clear denominators.
"""
from fractions import Fraction
from itertools import combinations, permutations
from random import Random

N = 5
IND = range(N)
M = range(4)                    # spacetime coordinates, time first
PAIRS = list(combinations(M, 2))
SP = range(3)                   # spatial coordinates, starting at zero


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in IND) for i in IND)


ZERO = matrix(lambda i, j: 0)
I = matrix(lambda i, j: int(i == j))
P = matrix(lambda i, j: int(i == j and i < 2))
Q = matrix(lambda i, j: int(i == j and i >= 2))


def add(*args):
    return matrix(lambda i, j: sum(a[i][j] for a in args))


def scale(c, a):
    return matrix(lambda i, j: c*a[i][j])


def sub(a, b):
    return add(a, scale(-1, b))


def adj(a):
    return matrix(lambda i, j: a[j][i].conjugate())


def mul(a, b):
    return matrix(lambda i, j: sum(a[i][k]*b[k][j] for k in IND))


def comm(a, b):
    return sub(mul(a, b), mul(b, a))


def tr(a):
    return sum(a[i][i] for i in IND)


def pair(a, b):
    return sum(a[i][j]*b[j][i] for i in IND for j in IND)


def diag(a):
    return matrix(lambda i, j: a[i][j] if (i < 2) == (j < 2) else 0)


def off(a):
    return sub(a, diag(a))


def sign(p):
    return (-1)**sum(x > y for x, y in combinations(p, 2))


def wedge(x, y):
    """Top coefficient of tr(x wedge y) for two matrix-valued two-forms."""
    return sum(sign(p+q)*pair(x[p], y[q]) for p in PAIRS for q in PAIRS
               if len(set(p+q)) == 4)


def curvature(a, da):
    # da[mu,nu] is the ordinary derivative of a[nu] in direction mu.
    return {(i, j): add(sub(da[i, j], da[j, i]), comm(a[i], a[j]))
            for i, j in PAIRS}


def split(A, dA):
    """Check Gauss, Codazzi, determinant, quartic and transgression at a jet."""
    assert all(adj(x) == scale(-1, x) and tr(x) == 0
               for x in list(A)+list(dA.values()))
    a, b = list(map(diag, A)), list(map(off, A))
    da = {p: diag(z) for p, z in dA.items()}
    db = {p: off(z) for p, z in dA.items()}
    F, R = curvature(A, dA), curvature(a, da)
    H = {p: comm(b[p[0]], b[p[1]]) for p in PAIRS}
    C = {(i, j): add(sub(db[i, j], db[j, i]), comm(a[i], b[j]),
                     comm(b[i], a[j])) for i, j in PAIRS}
    for p in PAIRS:
        assert diag(F[p]) == add(R[p], H[p])
        assert off(F[p]) == C[p]
        assert tr(R[p]) == tr(F[p]) == 0
    assert wedge(H, H) == 0
    # Differentiate tr(B wedge D_a B) directly with affine test fields.
    # Terms with symmetric second partial derivatives cancel in the alternation.
    dT = 0
    for i, j, k, l in permutations(M):
        if k < l:
            dc = add(comm(da[i, k], b[l]), comm(a[k], db[i, l]),
                     comm(db[i, k], a[l]), comm(b[k], da[i, l]))
            dT += sign((i, j, k, l))*(pair(db[i, j], C[k, l])+pair(b[j], dc))
    total, bands = wedge(F, F), wedge(R, R)
    assert total-bands == dT == 2*wedge(R, H)+wedge(C, C)
    return total, bands, dT


def jets():
    rng = Random(168)

    def rand():
        z = matrix(lambda i, j: rng.randint(-2, 2)+1j*rng.randint(-2, 2))
        u = sub(z, adj(z))
        return matrix(lambda i, j: u[i][j]-int(i == j == 0)*tr(u))

    nonzero = 0
    for _ in range(24):
        out = split([rand() for _ in M], {(i, j): rand() for i in M for j in M})
        nonzero += int(out[2] != 0)
    assert nonzero > 0
    print('24 traceless unitary connection jets pass all splitting identities.')


def generators(a, b):
    """Embed the three -i times Pauli matrices in slots a,b."""
    t = [matrix(lambda i, j: entries.get((i, j), 0)) for entries in
         ({(a, b): -1j, (b, a): -1j},
          {(a, b): -1, (b, a): 1},
          {(a, a): -1j, (b, b): 1j})]
    for i in SP:
        assert comm(t[i], t[(i+1) % 3]) == scale(2, t[(i+2) % 3])
        assert all(pair(t[i], t[j]) == -2*int(i == j) for j in SP)
    return t


T = generators(2, 3)            # inside the fine band
S = generators(0, 4)            # straddles coarse and fine


def dynamics(f, df, u, du, m2):
    """Test the full field equations on homogeneous ansatz data, g=1."""
    ddf = -8*f**3
    ddu = [-4*u[i]*sum(u[j]**2 for j in SP if j != i)
           -m2*u[i]*int(i < 2) for i in SP]

    def potential(x, y):
        return [add(scale(x, T[i]), scale(y[i], S[i])) for i in SP]

    A, E, ddA = potential(f, u), potential(df, du), potential(ddf, ddu)
    DP = [comm(z, P) for z in A]
    B = [comm(A[(i+1) % 3], A[(i+2) % 3]) for i in SP]
    # Gauss constraint, projector equation, then the three spatial equations.
    assert add(*(comm(A[i], E[i]) for i in SP)) == ZERO
    assert comm(P, add(*(comm(A[i], DP[i]) for i in SP))) == ZERO
    for i in SP:
        force = add(*(comm(z, comm(z, A[i])) for z in A))
        assert ddA[i] == add(force, scale(m2, comm(P, DP[i])))
    twice_energy = sum(-pair(E[i], E[i])-pair(B[i], B[i])
                       +m2*pair(DP[i], DP[i]) for i in SP)
    assert twice_energy == 2*(3*(df**2+4*f**4)+sum(x*x for x in du)
                             +4*sum(x*x*y*y for x, y in combinations(u, 2))
                             +m2*(u[0]**2+u[1]**2))
    assert 3*df*(ddf+8*f**3)+sum(du[i]*ddu[i] for i in SP) + sum(
        4*u[i]*du[i]*sum(u[j]**2 for j in SP if j != i) for i in SP
    ) + m2*sum(u[i]*du[i] for i in (0, 1)) == 0
    if not any(u+du):
        for i in SP:
            # The three diagonal spatial stresses agree, all off-diagonal
            # stresses and the energy flux vanish.
            assert pair(E[i], E[i])+pair(B[i], B[i]) == -2*(df**2+4*f**4)
            for j in SP:
                if i != j:
                    assert pair(E[i], E[j]) == pair(B[i], B[j]) == pair(E[i], B[j]) == 0
    dA = {(i, j): E[j-1] if i == 0 and j else ZERO for i in M for j in M}
    total, bands, dT = split([ZERO]+A, dA)
    assert bands == -24*f*f*df
    assert dT == -8*sum(du[i]*u[(i+1) % 3]*u[(i+2) % 3] for i in SP)
    return tuple(int(z.real) for z in (total, bands, dT))


def fields():
    z = [0]*3
    aligned = dynamics(1, 1, z, z, 1)
    mixed = dynamics(1, 1, [-1]*3, [-1]*3, 1)
    assert aligned == (-24, -24, 0) and mixed == (0, -24, 24)
    print('Ambient, band and exact correction densities at unit initial data')
    print('aligned', aligned, 'mixed', mixed)
    for n in (-2, -1, 0, 1, 2):
        dynamics(n, 2-n, z, z, 1)
        dynamics(n, 2-n, [n, n+2, 1], [1, 0, n-3], 3)
    print('Gauss, projector, field, energy and aligned stress checks pass.')


def times(u, v):
    # Formal (A + sqrt(3) B)(C + sqrt(3) D).
    a, b = u
    c, d = v
    return add(mul(a, c), scale(3, mul(b, d))), add(mul(a, d), mul(b, c))


def star(z):
    return adj(z[0]), adj(z[1])


def histories():
    # Integrated phases in units of pi. Work on the fine triplet.
    assert [3*Fraction(1, 4)*v for v in (Fraction(4, 9), Fraction(2, 3))] == [
        Fraction(1, 3), Fraction(1, 2)]
    H = scale(-1, mul(T[0], T[0]))
    J = sub(Q, H)
    x = (add(H, scale(2, J)), scale(-1, T[0]))   # 2X
    y = (sub(J, T[1]), ZERO)                       # Y
    arm0, arm1 = times(y, x), times(x, y)
    for a in (arm0, arm1):
        assert times(star(a), a) == times(a, star(a)) == (scale(4, Q), ZERO)
    c = times(star(arm0), arm1)                    # 4C
    assert c == times(star(x), star(x))
    assert tr(c[0]) == tr(c[1]) == 0
    assert times(c, times(c, c)) == (scale(64, Q), ZERO)
    print('Timelike paths give unitary arms, relative trace 0 and relative cube I.')


if __name__ == '__main__':
    jets()
    fields()
    histories()
    print('PASS')
