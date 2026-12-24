"""Exact six-observer witness for the limiting wave overlap. No evolution solver."""

from fractions import Fraction as Q
from itertools import product as tuples

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def cross(x, y):
    a, b, c = x
    d, e, f = y
    return [b*f-c*e, c*d-a*f, a*e-b*d]


def apply(A, x):
    return [dot(row, x) for row in A]


def transpose(A):
    return [list(row) for row in zip(*A)]


def product(A, B):
    return [[dot(row, col) for col in transpose(B)] for row in A]


def det(A):
    return dot(A[0], cross(A[1], A[2]))


def size2(A):
    return sum(dot(row, row) for row in A)


def skew(x):
    x, y, z = x
    return [[0, -z, y], [z, 0, -x], [-y, x, 0]]


def add(A, t, B):
    return [[a+t*b for a, b in zip(row, vec)] for row, vec in zip(A, B)]


def rank(rows):
    rows = [list(map(Q, row)) for row in rows]
    i = 0
    for j in range(len(rows[0])):
        pivot = next((k for k in range(i, len(rows)) if rows[k][j]), None)
        if pivot is None:
            continue
        rows[pivot], rows[i] = rows[i], rows[pivot]
        rows[i] = [v/rows[i][j] for v in rows[i]]
        for k in range(i+1, len(rows)):
            rows[k] = [v-rows[k][j]*w for v, w in zip(rows[k], rows[i])]
        i += 1
    return i


def radial(u):
    # s=2, ball radius 1. H(q)=1-q in the moment integrals.
    r = 2 + u
    I = (1-u**2)/2 - (1-u**3)/3
    J = (r*r-4)*I + (1-u**4)/4 - (1-u**5)/5
    h = 2*r*(r*u*u*(1-u)-2*I)/J
    a = 2*r*u*I/J - 2 - h
    return a, h  # normalized by the positive tangential derivative


a, h = radial(Q(4, 5))
b, j = radial(Q(9, 10))
assert a < -h < -1 and b < -j < -1
assert (a*a-1)/(h*h) > (b*b-1)/(j*j) > 1 and h < j
assert (Q(14, 5)**2 + Q(29, 10)**2)/4 > 4  # d>2
E = [[h, a, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
F = [[0, 1, 0, 0], [j, 0, b, 0], [0, 0, 0, 1]]
alpha = (3-a)/h
p, q = j*alpha, -a*j/h
H = [[Q(1, 3), p/3, 0], [0, b, 0], [0, 0, 1]]
vstar = [-a/h, 1, 0, 0]
k = [1, q, 0]
assert apply(E, vstar) == [0, 0, 0] and apply(F, vstar) == k
K = product(H, skew(k))
T = product(product(transpose(E), K), F)
assert all(T[i][l] == -T[l][i] for i in range(4) for l in range(4))
assert rank(K) == 2
U = product(transpose(K), K)
assert sum(U[i][i] for i in range(3))**2 < 2*size2(U)


def coefficients(v):
    return [x*y for x in apply(E, v) for y in apply(F, v)]


basis4 = [[int(i == l) for i in range(4)] for l in range(4)]
assert rank([coefficients([x+y for x, y in zip(u, v)])
             for u in basis4 for v in basis4]) == 8
print("Normalized (a,h) at the two radii:", (str(a), str(h)), (str(b), str(j)))
print("Full linear rank 8, unequal rank-two kernel singular values verified")

B = [[p*p-b*b/4, -p, 0], [-p, 1, 0], [0, 0, b*b]]
circle = [(1, 0), (-1, 0), (0, 1), (0, -1), (Q(3, 5), Q(4, 5))]
vel = [[alpha, 1, Q(y)/2, Q(z)/2] for y, z in circle]
for v in vel:
    m = apply(F, v)
    assert apply(transpose(H), apply(E, v)) == m and dot(m, apply(B, m)) == 0
assert rank(list(map(coefficients, vel))) == 5
sixth = [alpha, 1, 0, Q(1, 4)]
m = apply(F, sixth)
t = Q(1, 10**12)
vel.append([v+t*w for v, w in zip(sixth, vstar)])
assert all(v[0] > 0 and v[0]**2 > dot(v[1:], v[1:]) for v in vel)
assert rank(list(map(coefficients, vel))) == 6
gamma = t/(dot(m, apply(B, m))+t*dot(m, apply(B, k)))
ell = cross(k, m)
assert ell == [q/4, Q(-1, 4), p-q]
assert det(B) == -b**4/4


def kernel(x):
    return product(H, add(skew(x), -gamma*dot(ell, x), B))


def determinant_identity(x):
    z = -gamma*dot(ell, x)
    return det(H)*z*(dot(x, apply(B, x))+z*z*det(B))


axes = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
assert rank([[v for row in kernel(x) for v in row] for x in axes]) == 3
for x in axes:
    X = kernel(x)
    assert all(dot(apply(E, v), apply(X, apply(F, v))) == 0 for v in vel)
for i in range(4):
    for l in range(4):
        x = [1, i, l]  # homogeneous cubic, 4 by 4 interpolation grid
        assert det(kernel(x)) == determinant_identity(x)
print("Six future-timelike velocities, rank 6 and cubic kernel identity verified")

# Uniform bounds for all |x|=1. See the proof for the singular-value argument.
assert size2(H) < 60**2 and abs(b)/3 > 60*Q(3, 10)
assert size2(B) < 6000**2 and dot(ell, ell) < 25**2 and abs(gamma) < t/500
eta = Q(2, 10**8)
assert 60*6000*25*t/500 < eta
assert Q(3, 10) > 2*eta
eps = Q(1, 10**5)
assert 120*2*eta < eps
G = product(transpose(H), H)
G0 = [[G[i][l] - int(i == l) for l in range(2)] for i in range(2)]
assert G[2] == [0, 0, 1] and G0[0][0] == -Q(8, 9)
assert G0[1][0] == p/9 and G0[1][1] == p*p/9+b*b-1
assert G0[0][0]*G0[1][1]-G0[0][1]**2 < -50**2
zmax = eps/50
tol = Q(2, 10**5)
assert 4*abs(p-q)*zmax < tol
assert b*b*zmax**2 + gamma**2*25**2*abs(det(B)) < tol**2


def poly(x, y):
    return (p*p/9+b*b-1)*x*x - 2*p*x*y/9 - Q(8, 9)*y*y


slopes = [q, p+b/2, p-b/2]
assert all(abs(r) < 90 and abs(poly(1, r)) > 140 for r in slopes)
assert Q(1, 100)**2+(Q(90, 100)+tol)**2+zmax**2 < 1
assert 140*Q(1, 100)**2 - tol*(2*abs(p)/9+Q(8, 9)*91) > eps
print("Uniform exclusion bounds verified for both chord types at t = 10^-12")



def cos2(u, v):
    return dot(u,v)**2/(dot(u,u)*dot(v,v))


def evaluate(t):
    return [1,t,t*t,t**4]


menu = [evaluate(Q(i,2000)) for i in range(1,954)]
assert all(dot(v[1:],v[1:])<1 for v in menu)
assert rank([coefficients(v) for v in menu[:8]])==8
assert sorted({x+y for x,y in tuples([0,1,2,4], repeat=2)})==[0,1,2,3,4,5,6,8]
n1,n2 = [1,-h/a,0,0],[1,0,-j/b,0]
assert not any(apply(E,n1)) and not any(apply(F,n2))
assert rank([[v[0]*v[2]-v[1]**2,v[0]*v[3]-v[2]**2] for v in [n1,n2]])==2
print('Explicit menu: 953 future timelike directions, rank 8 and polynomial conditions verified')
triple = [[1,0,0,0],[3,1,0,1],[4,0,1,-1]]
assert all(v[0]**2>dot(v[1:],v[1:]) for v in triple)
A1,A2 = [[apply(Z,v) for v in triple] for Z in (E,F)]
assert det(A1)*det(A2)
for i in range(3):
    j,l = (i+1)%3,(i+2)%3
    assert cos2(A1[i],A1[j])!=cos2(A2[i],A2[j])
    assert cos2(A1[i],cross(A1[j],A1[l]))!=cos2(A2[i],cross(A2[j],A2[l]))


def lead(u):
    a,w = u[0],u[1:]
    out = [dot(u,u)]
    for v,b0 in zip(A1,A2):
        out.append((a*a-dot(w,w))*dot(v,b0)+2*dot(w,b0)*dot(w,v)+2*a*dot(v,cross(w,b0)))
    return out


quad = {}
for i in range(4):
    for j in range(i,4):
        u,v = basis4[i],basis4[j]
        t = tuple(a+b for a,b in zip(u,v))
        quad[t] = lead(u) if i==j else [a-b-c for a,b,c in zip(lead(t),lead(u),lead(v))]


def powers(n):
    return [t for t in tuples(range(n+1),repeat=4) if sum(t)==n]


ranks = []
for degree in range(2,6):
    labels = powers(degree)
    rows = []
    for t in powers(degree-2):
        coeff = [quad.get(tuple(x-y for x,y in zip(m,t)),[0]*4) for m in labels]
        rows.extend(transpose(coeff))
    ranks.append(rank(rows))
assert ranks==[4,16,34,56]
print('Adaptive triple: independent images, all six angles differ, ranks', ranks)
print('PASS')
