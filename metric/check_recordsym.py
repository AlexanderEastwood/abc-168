"""Exact algebra tests for recordsym.md. Standard library only."""
from fractions import Fraction as Q
from itertools import combinations, product

AXES = range(3)
I = tuple(tuple(int(i == j) for j in AXES) for i in AXES)


def transpose(a):
    return tuple(zip(*a))


def mul(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in transpose(b))
                 for row in a)


def mix(a, b, u=1, v=1):
    return tuple(tuple(u*x+v*y for x, y in zip(s, t)) for s, t in zip(a, b))


def gram(a):
    return mul(transpose(a), a)


def rank(rows):
    pivots = {}
    for row in rows:
        r = list(map(Q, row))
        for j in range(len(r)):
            c = r[j]
            if not c:
                continue
            if j in pivots:
                r = [x-c*y for x, y in zip(r, pivots[j])]
            else:
                pivots[j] = [x/c for x in r]
                break
    return len(pivots)


def eps(i, j, k):
    return (j-i)*(k-i)*(k-j)//2


def circle(s):
    s = Q(s)
    return (1-s*s)/(1+s*s), 2*s/(1+s*s)


def boost_test():
    count = 0
    for x, y, ratio in product(range(-6, 7), range(-3, 4), (Q(1, 4), Q(1), Q(5))):
        e, b = circle(Q(x, 4))
        r = Q(y, 5)
        c, s = (1+r*r)/(1-r*r), 2*r/(1-r*r)
        tetrad = ((c,s,0,0), (s,c,0,0), (0,0,1,0), (0,0,0,1))
        def curvature(v, w):
            return tuple(e*(v[0]*w[i+1]-v[i+1]*w[0]) +
                         b*sum(eps(i,j,k)*v[j+1]*w[k+1] for j,k in product(AXES, repeat=2))
                         for i in AXES)
        E = transpose([curvature(tetrad[0], v) for v in tetrad[1:]])
        B = transpose([curvature(tetrad[j], tetrad[k]) for j,k in ((2,3),(3,1),(1,2))])
        M = gram(mix(E, B, 1, ratio))
        d = (e+ratio*b)**2
        spread = (1+ratio**2)*(e*e+b*b)*s*s
        assert M == ((d,0,0), (0,d+spread,0), (0,0,d+spread))
        count += 1
    print("Exact boosted Gram tests:", count)


def ratios_test():
    c, s = circle(Q(1, 100))
    R = ((1,0,0), (0,c,-s), (0,s,c))
    pairs = list(combinations(map(Q, (1,2,3,4,5)), 2))
    for u,v in pairs:
        E = mix(I, R, v*(1+u)/(v-u), -u*(1+v)/(v-u))
        B = mix(I, R, -(1+u)/(v-u), (1+v)/(v-u))
        for w in (u,v):
            assert gram(mix(E,B,1,w)) == mix(I,I,(1+w)**2,0)
        G = gram(mix(E,B,1,7))
        assert G[0][0] != G[1][1]
        X = mix(mul(E,transpose(B)), mul(B,transpose(E)))
        assert X[0][0] > 0 and X[1][1] > 0 and X[0][0] != X[1][1]
        assert X[1][1] == X[2][2] and not any(X[i][j] for i,j in product(AXES,repeat=2) if i!=j)
    print("Two-setting counterexamples, positive wedge matrix:", len(pairs))


def wedge(x, y):
    # Alternating forms are dictionaries keyed by increasing tuples.
    z = {}
    for a,v in x.items():
        for b,w in y.items():
            if set(a).intersection(b):
                continue
            c = tuple(sorted(a+b))
            sign = (-1)**sum(i > j for i in a for j in b)
            z[c] = z.get(c,0) + v*w*sign
    return z


def total(*terms):
    z = {}
    for n,x in terms:
        for k,v in x.items():
            z[k] = z.get(k,0) + n*v
    return z


def exterior_test():
    one = [{(i,):1} for i in range(4)]
    t, theta = one[0], one[1:]
    H = [wedge(theta[(i+1)%3], theta[(i+2)%3]) for i in AXES]
    U = [wedge(t,q) for q in theta]
    def residual(dt, T, alpha):
        out = []
        for i in AXES:
            j,k = (i+1)%3,(i+2)%3
            a = total((1,wedge(dt,theta[i])),(-1,wedge(t,T[i])),(1,wedge(alpha,H[i])))
            b = total((1,wedge(T[j],theta[k])),(-1,wedge(T[k],theta[j])),(-1,wedge(alpha,U[i])))
            for form in (a,b):
                out.extend(form.get(idx,0) for idx in combinations(range(4),3))
        return out
    rows = []
    for slot, pair in product(range(4), combinations(range(4),2)):
        args = [({pair:1} if slot == i else {}) for i in range(4)]
        rows.append(residual(args[0], args[1:], {}))
    assert rank(rows) == 24
    for n,alpha in enumerate(one):
        h, p = int(n == 0), [int(n == i+1) for i in AXES]
        dt = total(*[(-p[i], H[i]) for i in AXES])
        T = [total((h,H[i]), *[(eps(i,j,k)*p[j],U[k]) for j,k in product(AXES,repeat=2)])
             for i in AXES]
        assert not any(residual(dt,T,alpha))
    print("Exterior system rank 24, all four phase-gradient basis solutions")


def geometry_test():
    count = 0
    for x,f in product(range(-7,8),map(Q,range(-3,4))):
        e,b = circle(Q(x,4))
        K = f*f-b
        de,db = -2*f*b,2*f*e
        assert e*de+b*db == 0 and 2*f*e-db == 0
        # Product Schouten reconstructs every curvature component.
        P = tuple(tuple(K*Q(int(i==j),2) for j in range(4)) for i in range(4))
        g = tuple(tuple((-1 if i==0 else 1)*int(i==j) for j in range(4)) for i in range(4))
        for i,j,k,l in product(range(4), repeat=4):
            R = K*((i==k)*(j==l)-(i==l)*(j==k)) if min(i,j,k,l) > 0 else 0
            assert R == g[i][k]*P[j][l]-g[j][k]*P[i][l]-g[i][l]*P[j][k]+g[j][l]*P[i][k]
        if e*b:
            assert (K-f*f)/abs(b) == -(1 if b>0 else -1)
        count += 1
    print("Normalized field, internal curvature and Weyl tests:", count)


def memory_test():
    V = [((tuple(-x for x in I[i])),) + tuple(
        tuple(eps(j,i,k) for k in AXES) for j in AXES) for i in AXES]
    products = {}
    for i,j in product(AXES,repeat=2):
        a = mul(transpose(V[i]),V[j])
        products[i,j] = a
        assert mix(a,transpose(a)) == mix(I,I,2*int(i==j),0)
    assert any(products[0,1][j][k] for j,k in product(AXES,repeat=2))
    print("Four-dimensional rotational memory, all 9 block relations")


if __name__ == '__main__':
    boost_test()
    ratios_test()
    exterior_test()
    geometry_test()
    memory_test()
