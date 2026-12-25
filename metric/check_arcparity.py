"""Uniform signs and a three-outcome endpoint checked with exact arithmetic."""
from itertools import combinations, product
from fractions import Fraction as F

for m in range(2,13):
    rows = [r for r in product([-1,1],repeat=m) if sum(r) == 0]
    assert bool(rows) == (m % 2 == 0)
    if not rows:
        continue
    for i in range(m):
        assert sum(r[i] for r in rows) == 0
    for i,j in combinations(range(m),2):
        dot = F(sum(r[i]*r[j] for r in rows),len(rows))
        assert 1+(m-1)*dot == 0
    print("Outcomes",m,"balanced energy levels",len(rows))

# Up to a common phase, the three rows consist of powers of a primitive
# cube root omega. Each row sum is 2+omega. Its squared magnitude is
# (2+omega)(2+omega^2) = 4-2+1 = 3.
exps = [[int(i==j) for j in range(3)] for i in range(3)]
for i,j in product(range(3),repeat=2):
    diffs=sorted((a-b)%3 for a,b in zip(exps[i],exps[j]))
    assert diffs == ([0,0,0] if i==j else [0,1,2])
    assert sorted(exps[i])==[0,0,1]
    assert sorted(row[i] for row in exps)==[0,0,1]
print("Three cyclic shifts have equal component moduli and orthogonal rows")

for m in [8,64]:
    rows = [[(-1)**(bin(i & a).count("1")+b) for i in range(m)]
            for a in range(1,m) for b in (0,1)]
    assert all(sum(r)==0 for r in rows)
    assert all(sum(r[i] for r in rows)==0 for i in range(m))
    for i,j in combinations(range(m),2):
        assert sum(r[i]*r[j] for r in rows)==-2
    assert m%(m-1)
    print(m,"arithmetic summaries with",len(rows),"simple levels")

# Endpoint phase lists at cos(gamma)=4/5. Represent a complex entry
# as a + i b sqrt(1-t^2) with rational a,b and t=cos(alpha).
from itertools import permutations
for m in range(2,8):
    C=F(4,5)
    t=(m*C-1)/(m-1) if m%2 else C
    phases=[(t,1),(t,-1)]*(m//2)+[(F(1),0)]*(m%2)
    rows=set(permutations(phases))
    assert all(a*a+(1-t*t)*b*b==1 for a,b in phases)
    for i in range(m):
        assert sum(row[i][0] for row in rows)==len(rows)*C
        assert sum(row[i][1] for row in rows)==0
    for i,j in combinations(range(m),2):
        re=im=F(0)
        for row in rows:
            a,b=row[i]
            c,d=row[j]
            re+=(a-C)*(c-C)+(1-t*t)*b*d
            im+=(a-C)*d-(c-C)*b
        assert im==0 and re*(m-1)==-(1-C*C)*len(rows)
print("Endpoint construction for 2 through 7 answers, cos(gamma)=4/5")
for m in (8,64,512):
    assert all(t*(t+4)>=0 for t in range(-m,m+1,4))
    assert m+2<F((m-1)*(m+4),m)<m+3
print("Simple energy lower bound for 8, 64 and 512 labels")
