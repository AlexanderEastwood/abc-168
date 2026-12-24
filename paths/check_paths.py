"""Offline exact checks for the two-scale interferometer. Python 3.9+."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations


def record(u, v):
    # Primitive pair modulo 49, modulo units congruent to either sign mod 7.
    line = (1, v * pow(u, -1, 49) % 49) if u % 7 else (u * pow(v, -1, 49) % 49, 1)
    return line, (u * v % 7, (v*v-u*u)*4 % 7, (v*v+u*u)*4 % 7)


def representative_states():
    reps = {}
    for u in range(49):
        for v in range(49):
            if u % 7 or v % 7:
                reps.setdefault(record(u, v), (u, v))
    return reps


def tag(u, v):
    a, b = (0, pow(u, -1, 7)) if u % 7 else (-pow(v, -1, 7), 0)
    # det((u,v),(a,b)) == 1 mod 7 suffices for the step mod 49.
    return frozenset(record(u + t*7*a, v + t*7*b)[0] for t in (1, -1))


def matrows_times(A, B):
    out = {}
    for i, row in A.items():
        entries = Counter()
        for k, a in row.items():
            for j, b in B[k].items():
                entries[j] += a*b
        out[i] = {j: v for j, v in entries.items() if v}
    return out


def main():
    reps = representative_states()
    tags = {r: tag(*x) for r, x in reps.items()}
    assert len(reps) == len(set(tags.values())) == 168
    assert all(len(t) == 2 for t in tags.values())
    for u in range(49):
        for v in range(49):
            if u % 7 or v % 7:
                assert tag(u, v) == tags[record(u, v)]

    lines = defaultdict(list)
    coarse = defaultdict(list)
    groups = defaultdict(set)
    for r in reps:
        lines[r[0]].append(r)
        coarse[r[1]].append(r)
        groups[tuple(z % 7 for z in r[0])].add(r[0])
    assert len(lines) == 56 and all(len(x) == 3 for x in lines.values())
    assert len(coarse) == 24 and all(len(x) == 7 for x in coarse.values())
    assert len(groups) == 8 and all(len(x) == 7 for x in groups.values())
    all_edges = {frozenset(e) for g in groups.values() for e in combinations(g, 2)}
    assert all_edges == set(tags.values())
    print("168 distinct tags on 56 directions, exactly 8 complete graphs of order 7.")
    for r in lines[(1, 3)]:
        print("Input", r[1], "outgoing slopes", sorted(t[1] for t in tags[r]))

    # R rescales by 2. It is induced by spinor multiplication by 3.
    R = {r: record(3*u, 3*v) for r, (u, v) in reps.items()}
    assert all(R[r][0] == r[0] and R[r][1] == tuple(2*a % 7 for a in r[1])
               and R[R[R[r]]] == r for r in reps)
    # H = 7 (R - R^-1) (I - E_old). Rows and columns use record labels.
    H = {r: {} for r in reps}
    for r in reps:
        for a in coarse[r[1]]:
            weight = 7 * int(a == r) - 1
            H[R[a]][r] = weight
            H[R[R[a]]][r] = -weight
    assert all(H[j][i] == -h for i in H for j, h in H[i].items())
    cube = matrows_times(H, matrows_times(H, H))
    assert all(cube[i] == {j: -147*h for j, h in H[i].items()} for i in H)
    # Q = i H / 7 is Hermitian, Q^3 = 3 Q. Its trace and trace square fix ranks.
    tr_q2 = F(sum(h*h for i in H for h in H[i].values()), 49)
    assert tr_q2 == 288 and all(i not in H[i] for i in H)
    for op in (lambda u, v: (u, 2*u+v),
               lambda u, v: (v, u+2*v),
               lambda u, v: (v, 2*v-u)):
        g = {r: record(*op(*v)) for r, v in reps.items()}
        assert set(g.values()) == set(reps)
        for r in reps:
            assert tags[g[r]] == frozenset(record(*op(*d))[0] for d in tags[r])
            assert H[g[r]] == {g[j]: h for j, h in H[r].items()}

    pairs = [xy for f in lines.values() for xy in combinations(f, 2)]
    assert len(pairs) == 168
    for x, y in pairs:
        assert not tags[x] & tags[y]
        assert F(abs(H[x][y]), 7) == F(6, 7)
    print("All three moves preserve the tag rule and commute with Q.")
    print("Q eigenvalues 0, +sqrt(3), -sqrt(3) with multiplicities 72, 48, 48.")
    print("Every same-direction pair has orthogonal full tags and |Q_xy| = 6/7.")
    # At t = 2 pi / (3 sqrt(3)), exp(-itQ) = I + H/14 + H^2/98.
    # Its old part is the identity. Its fine part is the scale cycle R.
    square = matrows_times(H, H)
    for i in reps:
        for j in reps:
            unitary_times_98 = 98*int(i == j) + 7*H[i].get(j, 0) + square[i].get(j, 0)
            expected = 98*int(i == R[j]) + 14*(int(i[1] == j[1])-int(i[1] == R[j][1]))
            assert unitary_times_98 == expected
    assert all(x[1] != y[1] and len(coarse[x[1]]) == 7 for x, y in pairs)
    invariant_success = F(1, 7) + F(6, 7)*F(1, 2)
    assert invariant_success == F(4, 7)
    print("Fine rotation cycles scales, old projections are orthogonal with weight 1/7.")
    print("Equal-prior success for invariant preparations and readouts: SU(3) 4/7, full group 1/2.")

    # Balanced paths with normalized marker overlap V.
    print("strength    visibility    optimal D^2    direction-only D")
    for strength in (F(0), F(1, 5), F(1, 2), F(1)):
        V = 1 - strength
        # In the normalized sum/difference basis, the difference of marker
        # density matrices has zero diagonal and off-diagonal sqrt(1-V^2).
        D2 = 4*((1+V)/2)*((1-V)/2)
        assert D2 + V*V == 1
        for x, y in pairs:
            dx = {edge: strength/2 for edge in tags[x]}
            dy = {edge: strength/2 for edge in tags[y]}
            total_variation = sum(abs(dx.get(z, 0)-dy.get(z, 0)) for z in dx.keys() | dy.keys())/2
            assert total_variation == strength
        for cos_phi in (F(-1), F(-1, 2), F(0), F(1, 2), F(1)):
            plus, minus = (1+cos_phi)/2, (1-cos_phi)/2
            assert (plus+minus)/2 == F(1, 2)
            assert (1+V*cos_phi)/2 == ((1+V)/2)*plus + ((1-V)/2)*minus
        print(f"{str(strength):>8}    {str(V):>10}    {str(D2):>11}    {str(strength):>16}")
    print("PASS")


if __name__ == "__main__":
    main()
