"""Enumerate unsigned primitive normals and map each to its Lean energy key."""
from collections import Counter
def unit(r): return r+1+r//6
def sign(a,n):return min(a,n-a)
def lag(r):
    i=pow(unit(r),-1,49)
    return i if i%7<=3 else 49-i
def key(r):
    h=lag(r)
    return h%7-1,h//7
def fold(r):
    s=r%42
    return min(s,41-s)
def group(r): return sign(unit(r)%7,7)-1
def base(d): return d%49 if d<343 else 49+(d-343)%7
def chart(d): return (1,d) if d<343 else (7*(d-343),1)
basis=Counter()
normals=set()
for d in range(392):
    bc=base(d)
    l=d//49 if d<343 else (d-343)//7
    x,y=chart(d)
    assert (x,y)==((1,bc+49*l) if bc<49 else (7*(bc-49)+49*l,1))
    for r in range(147):
        a=unit(r)
        v=a*x%343,a*y%343
        assert (v[0]%7 or v[1]%7) and v not in normals
        assert (-v[0]%343,-v[1]%343) not in normals
        normals.add(v)
        b,j=key(r)
        assert b in range(3) and j in range(7)
        assert (a*(7*(b+1)+49*j))%343 in [7,343-7]
        assert key(r)==key(fold(r))
        assert b==(0,2,1)[group(fold(r))]
        basis[bc,l,b,j]+=1
assert set(basis.values())=={7} and len(basis)==8232 and len(normals)==57624
assert [[r for r in range(21) if group(r)==i] for i in range(3)]==[
    [0,5,6,11,12,17,18], [1,4,7,10,13,16,19], [2,3,8,9,14,15,20]]
print('normal count',len(normals),'distinct Lean keys',len(basis),'multiplicity',set(basis.values()))
