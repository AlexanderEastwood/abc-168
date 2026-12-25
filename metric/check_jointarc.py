"""A 168-request witness for the simultaneous obstruction.

Lowercase a denotes an inverse A request. All calculations are exact.
"""
from fractions import Fraction as F


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def mul(x, y):
    return tuple(tuple(sum(a*b for a, b in zip(row, col))
                       for col in zip(*y)) for row in x)


def tr(x):
    return tuple(zip(*x))


def power4(x):
    x = mul(x, x)
    return mul(x, x)


w = 'AAAASaaaaaSaSaaSAAASASAAASaaSaSaaaaaSAAAA'
assert w == w[::-1] and 4*len(w)+4 == 168
# D conjugates A to A^-1 and S to S in the integer triple group.
# Thus D conjugates this palindrome to its inverse. (w_i D_j w_i D_k)^2
# applies w^4 exactly at the type with prefix 100 in the order i,j,k.
pair = {'A': ((1, 0), (2, 1)), 'a': ((1, 0), (-2, 1)), 'S': ((0, 1), (1, 0))}
g = eye(2)
for ch in w:
    g = mul(g, pair[ch])
assert tuple(tuple(x % 49 for x in row) for row in g) == ((1, 0), (39, 1))
# w^4 modulo 49 is the shear [[1,0],[9,1]], nontrivial modulo seven.
print('168 requests isolate a shear by 9 modulo 49.')
# Write rho(A) as the integer matrix below divided by 221.
A = ((85, -204, 0, 0, 0), (204, 85, 0, 0, 0),
     (0, 0, 195, -104, 0), (0, 0, 104, 195, 0), (0, 0, 0, 0, 221))
S = tuple(eye(5)[j] for j in (4, 3, 2, 1, 0))
rot = {'A': A, 'a': tr(A), 'S': S}
m = eye(5)
for ch in w:
    m = mul(m, rot[ch])
m = power4(m)
d = 221**(4*(len(w)-w.count('S')))
assert mul(m,tr(m)) == tuple(tuple(d*d*x for x in row) for row in eye(5))
f = F(sum((m[i][j]-d*(i==j))**2 for i in range(5) for j in range(5)), d*d)
assert f < F(511, 1000000)
assert f/(1-f/8) < F(24,1000)**2
print('Squared Frobenius error below 511/1000000. Sum of principal angles below 24/1000.')
forward = 'AAAASDAAAAASASAASDAAASASAAASDAASASAAAAASDAAAA'
assert len(forward)*4+4 == 184
backwards = False
normal = ''
for ch in forward:
    if ch == 'D':
        backwards = not backwards
    else:
        normal += 'a' if backwards and ch == 'A' else ch
assert not backwards and normal == w
print('The same source word is available in 184 forward requests.')

# Cross-check the forward spelling on all eight types over the integers.
from itertools import product
pair['D'] = ((-1, 0), (0, 1))
rot['D'] = tuple(tuple((-1 if i in (1, 3) else 1)*z for z in row)
                 for i, row in enumerate(eye(5)))
for i, j, k in product((0, 1), repeat=3):
    word = (forward*i + 'D'*j + forward*i + 'D'*k)*2
    q, r = eye(2), eye(5)
    for ch in word:
        q, r = mul(q, pair[ch]), mul(r, rot[ch])
    active = (i,j,k) == (1,0,0)
    expected = power4(g) if active else eye(2)
    assert q == expected or q == tuple(tuple(-x for x in row) for row in expected)
    assert r == (m if active else tuple(tuple(221**word.count('A')*x for x in row)
                                         for row in eye(5)))
print('Integer pair and rotation checks passed on all eight types.')


# Nonidentity permutations over an identity coarse action have a 7-cycle.
# Every matrix is projectively of the form I+7B. Subtract B_22 I from B.
lines = [(1, j) for j in range(49)] + [(7*j, 1) for j in range(7)]


def image(a, b, c, p):
    x, y = p
    r = ((1+7*a)*x+7*b*y) % 49
    s = (7*c*x+y) % 49
    if r % 7:
        return 1, s*pow(r, -1, 49) % 49
    return r*pow(s, -1, 49) % 49, 1


for a, b, c in product(range(7), repeat=3):
    moved = 0
    for p in lines:
        q = image(a, b, c, p)
        moved += q != p
        assert all((f-g) % 7 == 0 for f, g in zip(q, p))
        for _ in range(6):
            q = image(a, b, c, q)
        assert q == p
    assert bool(moved) == bool(a or b or c)
print('All 343 relative line actions over the coarse identity checked.')

indices=[i for i in range(1,12) if i!=7]
assert len(indices)==10 and sum(indices)==59
assert all(i%7 and (i in (1,8) or i-1 in indices) for i in indices)
assert 4 in indices and 4+4==8
assert F(21+3,168)==F(1,7)
assert (F('0.560')-F(1,512))**2>F(6,20)*(1+F(19,512))
m=F(511,10**6)
ss=m/(2*(1-m/8))
assert 5*ss<16*F('0.00894')**2
assert ss/2<F('0.000128')
t=F(9,10)
assert F(44,49)<t and 1-t*t/2+t**4/24-t**6/720>F(31,50)
assert F('0.62')-F('5.9')*F('0.009')==F('0.5669')>F('0.560')
print('Target average below 0.560. Source average above 0.5669.')
print('Ten positive powers suffice. The angular consistency threshold is 2 pi / 7.')

assert F(132,343)+11*F(24,1000)<F('0.65')
assert (2-F('0.65')**2)**2>2
print('Each individual optimization gives error below 0.65.')

# Opposite semicircles of the record spectra with 80 common units removed.
assert (21**4 * 168**10) % 3584 == 0
src = [0]*216 + [j for j in range(1,25) for _ in range(64)]
dst = [j for j in range(1,25) for _ in range(73)]
assert len(src)==len(dst)==1752
assert {y-x for x,y in zip(src,dst)}==set(range(4))
print('Record matching within three steps confirmed.')
