"""Pair capacities, weighted moments, and exact Walsh construction checks."""
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb

for m in [8,64,512,4096]:
    d = m//4+1
    M = F(m,(m-1)*(m+4))
    assert ceil(F(m-2,4*(m-1))/M) == d
    assert F(m,4*(m-1)) == d*M
    assert ceil(F(d*comb(m,2),comb(m//2,2))) == m+6
    assert ceil(F((m-1)*d,m//2-1)) == m//2+3
    assert (m//2+3)*(m//2-1)-(m-1)*d == m//4-2
    assert 1/M-m == 3-F(4,m)
    if m >= 64:
        assert 5*(m//4-1)>m and m//4+6>16
        assert 25*(2-F(4,m))**2>(20+F(100,m))*(4+F(4,m))
        assert m-1>8+3*m//4
        assert [z for z in range(-m-7,m+8) if z%4==1 and abs(z+1+F(4,m))<=4+F(4,m)]==[-3,1]
    print("Answers",m,"pair requirement",d,"lower bound",m+6+2*(m>=64))

lists = [x for x in product((-1,1), repeat=8) if sum(x)==0]
assert len(lists)==70
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

assert {dot(x,y) for x in lists for y in lists} == {-8,-4,0,4,8}
assert all(sum(1 for a,b in combinations(x,2) if a==b==1)==6 for x in lists)
rows = [tuple((-1)**(bin(a&i).count("1")+b) for i in range(8))
        for a in range(1,8) for b in (0,1)]
assert len(set(rows))==14 and set(rows)<=set(lists)
assert all(sum(col)==0 for col in zip(*rows))
for i,j in combinations(range(8),2):
    assert sum(x[i]==x[j]==1 for x in rows)==3
    assert F(sum(x[i]*x[j] for x in rows),14) == F(-1,7)
print("Eight answers, 70 candidate lists, 14-list construction, 28 pair checks")
