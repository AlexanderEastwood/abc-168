"""Exact verification of a finite-word spectral witness."""
from fractions import Fraction as F
from math import gcd


def rotation_power(x, y, d, exponent):
    a, b, c = 1, 0, 1
    while exponent:
        if exponent & 1:
            a, b, c = a*x-b*y, a*y+b*x, c*d
        x, y, d = x*x-y*y, 2*x*y, d*d
        exponent //= 2
    assert a*a+b*b == c*c and a > 0
    return F(abs(b),a)


m = 561
assert gcd(m,49) == 1
u=rotation_power(5,12,13,4*m)
v=rotation_power(15,8,17,4*m)
assert u<F(18,1000) and v<F(94,1000)
assert F(112,1000)<F(6,49)
print("Both principal angles have sum of absolute values below 112/1000.")
# Relative spectral ranks in units of d/3584 on a fixed coarse sector.
one=F(1,8)+F(7,8*49)
rest=F(7,8*49)
src=one+rest*(1+F(1,4))
tgt=F(1,512)+F(511,512)*F(8,49)
assert 3584*src==592 and 3584*tgt==591
print("Source closed arc mass at least 592/3584. Target open arc mass at most 591/3584.")


"""A 132-request witness for the same single-word obstruction.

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


w = 'ASAASaSASaSaSaSAASaSaSaSASaSAASA'
assert w == w[::-1] and 4*len(w)+4 == 132
# D conjugates A to A^-1 and S to S in the integer triple group.
# Thus D conjugates this palindrome to its inverse. (w_i D_j w_i D_k)^2
# applies w^4 exactly at the type with prefix 100 in the order i,j,k.
pair = {'A': ((1, 0), (2, 1)), 'a': ((1, 0), (-2, 1)), 'S': ((0, 1), (1, 0))}
g = eye(2)
for ch in w:
    g = mul(g, pair[ch])
assert tuple(tuple(x % 49 for x in row) for row in g) == ((1, 44), (0, 1))
# w^4 modulo 49 is the shear [[1,29],[0,1]], nontrivial modulo seven.
print('132 requests isolate a shear by 29 modulo 49.')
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
assert f < F(14, 1000)
assert f/(1-f/8) < F(6,49)**2
print('Squared Frobenius error below 14/1000. Sum of principal angles below 6/49.')
forward = 'ASAASDASDASDASASASDAASDASASASDASDASDAASA'
assert len(forward)*4+4 == 164
backwards = False
normal = ''
for ch in forward:
    if ch == 'D':
        backwards = not backwards
    else:
        normal += 'a' if backwards and ch == 'A' else ch
assert not backwards and normal == w
print('The same source word is available in 164 forward requests.')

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

# Check the localized target using p inverse, in pair and rotation coordinates.
invw=w[::-1].translate(str.maketrans('Aa','aA'))
for i,j,k in product((0,1),repeat=3):
    word=(w*i+'D'*j+invw*i+'D'*k)*2
    q,r=eye(2),eye(5)
    for ch in word:
        q,r=mul(q,pair[ch]),mul(r,rot[ch])
    active=(i,j,k)==(1,1,1)
    expected=power4(g) if active else eye(2)
    assert q==expected or q==tuple(tuple(-x for x in row) for row in expected)
    assert r==(m if active else tuple(tuple(221**(word.count('A')+word.count('a'))*x for x in row)
                                         for row in eye(5)))
print('Target word isolates the same rotation and shear on the fourfold type.')
def atan(q,k):
    return sum((-1)**i*q**(2*i+1)/(2*i+1) for i in range(k+1))
assert F(31415926,10000000) < 16*atan(F(1,5),9)-4*atan(F(1,239),4)
assert 16*atan(F(1,5),10)-4*atan(F(1,239),3) < F(31415927,10000000)
assert 21**4*168**10*4**14 % (3584*256) == 0
from collections import Counter
from itertools import product
from fractions import Fraction as F
from math import factorial
# Rotations with signed plane angles u,v, ordered by absolute value.
# Compare both cosine roots to rational endpoints in units of Delta=2 pi/49.
s=F(sum(m[i][i] for i in range(5))-d, 2*d)
h=F(sum(m[i][j]*m[j][i] for i,j in product(range(5),repeat=2))+3*d*d,4*d*d)
def poly(c):
    return c*c-s*c+(s*s-h)/2
def cos(q,k):
    return sum((-1)**i*q**(2*i)/factorial(2*i) for i in range(k+1))
def bracket(r,lower):
    lo=cos(F(r,10000)*2*F(31415927,10000000)/49,5)
    hi=cos(F(r,10000)*2*F(31415926,10000000)/49,4)
    assert 0<lo<hi<1
    if lower:
        assert hi<s/2
    else:
        assert lo>s/2
    return poly(lo),poly(hi)
assert max(bracket(6191,True))<0<min(bracket(6192,True))
assert min(bracket(1736,False))>0>max(bracket(1737,False))
print('Angle magnitudes in units of 2 pi / 49 between 6191 and 6192, 1736 and 1737 ten-thousandths.')
X,Y=12383,3473
def val(v):
    i,j,k=v
    return i*20000+j*X+k*Y
def spread(v):
    i,j,k=v
    return abs(j)+abs(k)
def sub(u,v):
    return tuple(a-b for a,b in zip(u,v))
def spectrum(n,first,rest):
    parts=Counter()
    for signs in product((-1,1),repeat=2*n):
        j,k=sum(signs[:n])//2,sum(signs[n:])//2
        for i in range(-24,25):
            mult=(first if i==0 else rest)*(256//4**n)
            p=(i,j,k)
            shift=(val(p)+490000)//980000
            p=(i-49*shift,j,k)
            assert abs(val(p))+spread(p)<490000
            parts[p]+=mult
    keys=sorted(parts,key=val)
    assert sum(parts.values())==3584*256
    for a,b in zip(keys,keys[1:]):
        v=sub(b,a)
        assert val(v)>spread(v)
    return [[a,parts[a]] for a in keys]
a,b=spectrum(2,512,64),spectrum(4,80,73)
equal=0
while a and b:
    n=min(a[-1][1],b[-1][1])
    diff=sub(a[-1][0],b[-1][0])
    assert abs(val(diff))+spread(diff)<=60000
    if diff in ((3,0,0),(-3,0,0)):
        equal+=n
    for group in (a,b):
        group[-1][1]-=n
        if not group[-1][1]:
            group.pop()
assert not a and not b and equal
print('Sorted fixed-sector spectra pair within three steps. Units at equality:',equal,'of',3584*256)

# Repeat for the longer witness with type component A^2244.
def cosine_power(a,b,d):
    x,y=1,0
    for j in range(2244):
        x,y=x*a-y*b,x*b+y*a
    return F(x,d**2244)
a,b=cosine_power(5,12,13),cosine_power(15,8,17)
s,h=a+b,a*a+b*b
assert max(bracket(7267,True))<0<min(bracket(7268,True))
assert min(bracket(1392,False))>0>max(bracket(1393,False))
X,Y=14535,2785
print('Longer witness angles times 10000 in units of 2 pi / 49 between 7267 and 7268, 1392 and 1393.')
a,b=spectrum(2,512,64),spectrum(4,80,73)
equal=0
while a and b:
    n=min(a[-1][1],b[-1][1])
    diff=sub(a[-1][0],b[-1][0])
    assert abs(val(diff))+spread(diff)<=60000
    if diff in ((3,0,0),(-3,0,0)):
        equal+=n
    for group in (a,b):
        group[-1][1]-=n
        if not group[-1][1]:
            group.pop()
assert not a and not b and equal
print('Sorted fixed-sector spectra pair within three steps. Units at equality:',equal,'of',3584*256)

assert sum(u + v == 0 and r + s == 0 for u,v,r,s in product((-1,1),repeat=4)) == 4
print("Four opposite spin pairs are guaranteed.")
