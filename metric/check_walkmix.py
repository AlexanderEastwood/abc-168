"""Verify the inequalities from the walkmix_table.txt recurrence certificate."""
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without optimization.")

m=115248
L=10**15
data=Path(__file__).with_name('walkmix_table.txt').read_text().splitlines()
rows={}
for line in data:
    n,lo,hi,q=map(int,line.split())
    assert 0<lo<=hi<L and q>0
    rows[n]=lo,hi,q
assert list(rows)==list(range(22,48))
# For 22 moves one mass exceeds the upper limit even allowing rounding.
assert 100*m*(rows[22][1]-22)>101*L
lo,hi,_=rows[23]
assert 100*m*(lo-23)>99*L and 100*m*(hi+23)<101*L
print("All 115248 masses within one percent of uniform starting at 23 letters")
for d,n in [(100,25),(1000,30),(10000,36),(100000,41),(1000000,47)]:
    lo,_,q=rows[n]
    assert lo-n>5*n*d and q*d*d < (lo-n-5*n*d)**2
    j=n-1
    _,hi,q=rows[j]
    assert q*d*d > (hi+j+5*j*d)**2
    print("Conditional mean below 1/%d for every permutation starting at %d letters"%(d,n))
