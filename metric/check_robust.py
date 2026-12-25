"""Exact combinatorial checks for the spectral obstruction. Standard library only."""
from fractions import Fraction as F
from itertools import product
from collections import Counter

def mul(x,y,m=49):
    a,b,c,d=x
    e,f,g,h=y
    return ((a*e+b*g)%m,(a*f+b*h)%m,(c*e+d*g)%m,(c*f+d*h)%m)

I=(1,0,0,1)
A=(1,0,2,1)
D=(-1,0,0,1)
for i,j,k in product((0,1),repeat=3):
    a=A if i else I
    b=D if j else I
    c=D if k else I
    x=I
    for g in (a,b,a,c)*2:
        x=mul(x,g)
    assert x==((1,0,8,1) if (i,j,k)==(1,0,0) else I)
print('Eight requests localize A^4 to any type with a single set bit among the first three.')

def fixed_records(x):
    a,b,c,d=x
    def key(u,v):
        direction=('a',v*pow(u,-1,49)%49) if u%7 else ('b',u*pow(v,-1,49)%49)
        return min((u%7,v%7),(-u%7,-v%7)),direction
    action={}
    for u,v in product(range(49),repeat=2):
        if not u%7 and not v%7:continue
        z=key(u,v)
        r=key(a*u+b*v,c*u+d*v)
        assert action.setdefault(z,r)==r
    assert len(action)==168
    cnt=Counter()
    for r in action:
        y,n=action[r],1
        while y!=r:
            n+=1
            y=action[y]
            assert n<=49
        cnt[n]+=1
    return cnt
assert fixed_records((1,0,8,1))=={1:21,49:147}
print('The localized permutation has 21 fixed records and three cycles of length 49.')

# Representatives modulo 7 may be conjugated and scaled to [[1,0],[1,1]].
# Check every lift of this single conjugacy representative, even ignoring determinant.
for a,b,c,d in product(range(7),repeat=4):
    y=(1+7*a,7*b,1+7*c,1+7*d)
    z=I
    for _ in range(7):
        z=mul(z,y)
    assert z==(1,0,7,1)
print('All 2401 lifts have the required seventh power.')

for weights,r in [(F(1,4),1),(F(1),6)]:
    src=weights*(F(1,8)+F(7,8*49))
    tgt=F(1,512)+F(511,512)*F(r,49)
    assert src>tgt
    print('Source mass at least',src,'target mass at most',tgt)
# 2 sin(pi/98)/8 > 1/125 via pi > 3.14 and sin(x) > x-x^3/6.
x=F(314,9800)
assert 2*(x-x**3/6)/8>F(1,125)
print('The generator lower bound exceeds 1/125 with exact sectors.')
