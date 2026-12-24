"""Check second-moment bounds in arrows.md from the integer table."""
from pathlib import Path

if not __debug__:
    raise RuntimeError("Use Python without -O.")

lines=Path(__file__).with_name('arrows_table.txt').read_text().splitlines()
tag,a,b=lines[0].split()
assert tag=="area"
rows={}
for line in lines[1:]:
    n,lo,hi,q,identity=map(int,line.split())
    assert 0<lo<=hi<10**14 and q>=identity>=0
    rows[n]=lo,hi,q,identity
assert list(rows)==list(range(22,56))
n=25
lo,hi,_,_=rows[n]
diff=int(a)-int(b)
assert 10000*(diff-50*n)>221*(hi+n)
assert 10000*(diff+50*n)<224*(lo-n)
print("Conditional signed area after 25 moves and full return: (0.0221, 0.0224)")
for d,n in [(100,37),(1000,54)]:
    lo,_,q,_=rows[n]
    assert lo-n>25*n*d and q*d*d < (lo-n-25*n*d)**2
    j=n-1
    _,hi,q,_=rows[j]
    assert q*d*d > (hi+j+25*j*d)**2
    print("Second moment within 1/%d for every permutation starting at %d letters"%(d,n))
