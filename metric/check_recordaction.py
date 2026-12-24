"""Exact finite examples for recordaction.md. Python 3.9+, no packages."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt


I = range(3)


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def cross(u, v):
    return tuple(u[j]*v[k]-u[k]*v[j] for i in I
                 for j, k in [((i+1) % 3, (i+2) % 3)])


def norm_squared(z):
    # Gaussian integers with small coordinates, so all operations are exact.
    assert z.real.is_integer() and z.imag.is_integer() and abs(z) < 10**7
    return int(z.real)**2+int(z.imag)**2


def quadrature():
    # Directions n/3. The 6 axes have total weight 13/40 and the
    # 24 permutations of (+/-2,+/-2,+/-1) have weight 27/40.
    axes = {n for n in product((-3, 0, 3), repeat=3) if dot(n, n) == 9}
    rest = {n for n in product((-2, -1, 1, 2), repeat=3) if dot(n, n) == 9}
    q = [(n, 52) for n in sorted(axes)]+[(n, 27) for n in sorted(rest)]
    assert len(q) == 30 and sum(w for n, w in q) == 960
    assert sum(w*n[0]**4 for n, w in q)*5 == 960*81
    assert sum(w*n[0]**2*n[1]**2 for n, w in q)*15 == 960*81
    return q


def overlap_tests():
    q = quadrature()
    units = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    # Reduced states times 18. Circular polarization has negative c.
    states = []
    for n, w in q:
        linear = [[2*x*y for y in n] for x in n]
        circular = [[9*(i == j)-n[i]*n[j]+3j*cross(n, units[j])[i]
                     for j in I] for i in I]
        states.append((linear, circular, w))
    tests = 0
    for z, (a, b, c) in enumerate([(2, 2, 2), (3, 3, -2)]):
        # a,b,c are expressed in units of 1/30.
        assert 9*a+3*(b+c) == 30
        for idx, roots in enumerate(product((0, 3, 4, 5), repeat=3)):
            other = [isqrt(25-r*r) for r in roots]
            assert all(r*r+s*s == 25 for r, s in zip(roots, other))
            for vals in (roots, other):
                def unitary(n, k):
                    # 9 times a reflection, followed by row phases.
                    return [[(1j)**((i+k*i*i+k) % 4) *
                             (9*(i == j)-2*n[i]*n[j]) for j in I] for i in I]
                u = unitary(q[idx % 30][0], idx)
                v = unitary(q[(7*idx+3) % 30][0], 2*idx+1)
                # Two effective Kraus maps scaled by 225.
                maps = [[[x[i][j]*s*vals[j] for j in I] for i in I]
                        for x, s in ((u, 3), (v, 4))]
                for i, j in product(I, repeat=2):
                    gram = sum(m[k][i].conjugate()*m[k][j] for k in I for m in maps)
                    assert gram == (45*vals[i])**2*(i == j)
                direct = sum(row[2]*norm_squared(sum(row[z][i][j]*m[j][i]
                             for i, j in product(I, repeat=2)))
                             for row in states for m in maps)
                t = sum(norm_squared(sum(m[i][i] for i in I)) for m in maps)
                skew = sum(norm_squared(m[i][j]-m[j][i]) for m in maps
                           for i, j in ((0, 1), (1, 2), (0, 2)))
                scale = 45**2*dot(vals, vals)
                score = a*t+(b+c)*scale-c*skew
                best = a*(45*sum(vals))**2+(b+c)*scale
                assert direct*30 == score*960*18**2
                assert score <= best and t+skew <= (45*sum(vals))**2
                tests += 1
    print("Real and circular polarization branch tests:", tests)


def stationary_tests():
    tested = positive_loss = 0
    for r in product(range(1, 6), repeat=3):
        # b_i are the normalized rates, sqrt(b_i) proportional to r_i.
        b = [Q(i*i, dot(r, r)) for i in r]
        R = Q(sum(r)**2, dot(r, r))
        g = [Q(sum(r), i) for i in r]
        assert dot(g, b) == R
        assert 3-R == Q(sum((i-j)**2 for i, j in
                         [(r[0], r[1]), (r[1], r[2]), (r[2], r[0])]), dot(r, r))

        def recovery_residual(db):
            ds_over_s = sum(Q(i, sum(r))*u/(2*x) for i, u, x in zip(r, db, b))
            return [h*(ds_over_s-u/(2*x)+1)-R for h, u, x in zip(g, db, b)]

        # Recovery trajectory from reciprocal-sum constraint.
        rates = [R/h-1 for h in g]
        db = [-2*x*(v-dot(b, rates)) for x, v in zip(b, rates)]
        assert sum(db) == 0 and recovery_residual(db) == [0, 0, 0]
        positive_loss += (R < 3)

        # Purity trajectory and its generally different field equation.
        db = [Q(1, 3)-x for x in b]
        H = dot(b, b)
        dH = 2*dot(b, db)
        assert all(2*u-dH+2*x-H == H for u, x in zip(db, b))
        if r == (1, 1, 2):
            assert recovery_residual(db) == [Q(-1, 6), Q(-1, 6), Q(1, 12)]
            ell = [u/x for u, x in zip(db, b)]
            dell = [-x-x*x for x in ell]
            R_rate = dot(db, g)/R
            for vol_rate, expected in [(R_rate, Q(17, 32)), (dH/H, Q(31, 48))]:
                lapse = (vol_rate+sum(ell))/4
                y = [lapse+x-(sum(ell)-v)/2 for x, v in zip(b, ell)]
                dy = [u-(sum(dell)-v)/2 for u, v in zip(db, dell)]
                # Omit common derivative of N'/N since taking differences.
                ric = [-dy[i]+(lapse-sum(y))*y[i] for i in I]
                assert ric[0]-ric[2] == expected
        tested += 1
    print("Homogeneous initial triples:", tested)
    print("Recovery-stationary examples with positive local loss:", positive_loss)
    print("Purity trajectory Ricci differences times lapse squared: 17/32 and 31/48")


def weight_tests():
    # X_i = 2 r_i^2 and F_i = r_i times the standard self-dual pair.
    cases = 0
    for r in product(range(1, 5), repeat=3):
        loss = 6*dot(r, r)-2*sum(r)**2
        for xi in product((-1, 0, 1), repeat=4):
            total = 0
            for i in I:
                j, k = (i+1) % 3, (i+2) % 3
                # Expand xi wedge (e_0i + e_jk) by alternating triples.
                components = {}
                for m, n in ((0, i+1), (j+1, k+1)):
                    for l in range(4):
                        if l in (m, n):
                            continue
                        key = tuple(sorted((l, m, n)))
                        sign = (-1)**((l > m)+(l > n)+(m > n))
                        components[key] = components.get(key, 0)+sign*xi[l]
                total += (3*r[i]-sum(r))**2*sum(x*x for x in components.values())
            assert 2*total == 3*loss*dot(xi, xi)
            cases += 1
    print("Pairs of sampling profiles, local residual identity:", cases)


def phase_tests():
    # Timelike-spacelike and complementary spatial columns of F, times 5.
    for z, target in [((5, 5, 5), 450j), ((4+3j, 4-3j, 5), 338j)]:
        f = [[z[i]*(1 if j == i else 1j if j == i+3 else 0)
              for j in range(6)] for i in I]
        for i, j in product(I, repeat=2):
            swap = f[j][3:]+f[j][:3]
            assert dot(f[i], [v.conjugate() for v in swap]) == 0
            assert dot(f[i], swap) == (2j*z[i]**2 if i == j else 0)
        gram = [[sum(row[i].conjugate()*row[j] for row in f)
                 for j in range(6)] for i in range(6)]
        if target == 450j:
            base = gram
        else:
            assert gram == base
        assert (2j*dot(z, z)).real == 0
        assert ((1+1j)*sum(z))**2 == target
    print("Same Hermitian Gram, distinct Lorentzian densities over 2i: 9 and 169/25")


if __name__ == "__main__":
    overlap_tests()
    stationary_tests()
    weight_tests()
    phase_tests()
