"""Check the smooth one-plane construction with exact dual numbers."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit('Checks require Python without -O.')


def mm(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def add(a, b):
    return [[x+y for x, y in zip(u, v)] for u, v in zip(a, b)]


def compose(g, h):
    a, da = g
    b, db = h
    return mm(a, b), add(mm(da, b), mm(a, db))


def test(d, y, a, b, dx, dz, dt, dy):
    # d = exp(t). Its directional derivative is d*dt.
    x, z = F(1, 3), F(-2, 5)
    L = [[1,0,0],[x,1,0],[z,0,1]]
    Li = [[1,0,0],[-x,1,0],[-z,0,1]]
    K = [[1,0,0],[0,d,d*y],[0,0,1/d]]
    Ki = [[1,0,0],[0,1/d,-d*y],[0,0,d]]
    vec = mm(mm(list(zip(*Ki)), Ki), [[0],[-2*b],[2*a]])
    p, q = vec[1][0], vec[2][0]
    R = [[1,p,q],[0,1,0],[0,0,1]]
    Ri = [[1,-p,-q],[0,1,0],[0,0,1]]
    dL = [[0,0,0],[dx,0,0],[dz,0,0]]
    # dv has no effect on the projected connection. Even unrelated
    # derivative values must drop out of the lower-right skew block.
    dR = [[0,F(17,19),-11],[0,0,0],[0,0,0]]
    dK = [[0,0,0],[0,d*dt,d*(dy+y*dt)],[0,0,-dt/d]]
    g, dg = compose(compose((L,dL),(R,dR)),(K,dK))
    gi = mm(mm(Ki,Ri),Li)
    assert mm(gi,g) == [[1,0,0],[0,1,0],[0,0,1]]
    w = mm(gi,dg)
    assert (w[1][2]-w[2][1])*F(1,2) == a*dx+b*dz+y*dt+dy*F(1,2)


if __name__ == '__main__':
    cases = 0
    vals = (F(-2,3), F(0), F(5,4))
    for d,y,a,b in product((F(1,2),F(1),F(3)), vals, vals, vals):
        for i in range(4):
            test(d,y,a,b,*(F(i == j) for j in range(4)))
            cases += 1
    print('Exact frame products and projected rotation coefficients:', cases)
    print('PASS')
