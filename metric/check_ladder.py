"""Two encodings of the full positive Pell ladder using the published matrices."""
from pathlib import Path
import sys
from math import gcd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'arithmetic'))
from returns import A,B,C,root,mv,spinors,system,triple,line

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

def val(a):
    assert a
    k=0
    while a%7==0:
        k+=1
        a//=7
    return k

states=set(system(7,49)[0])
assert len(states)==168
q,m=1,0
t1,t2=root,mv(A,root)
seen=[set(),set()]
previous=None
for n in range(1, 1030):
    q,m=3*q+4*m,2*q+3*m
    assert q*q-2*m*m==1
    assert val(m)==(1+val(n//3) if n%3==0 else 0)
    assert val(q-1)==2*val(m)
    pairs=((2*m-q,q),(q-m,q+m))
    labels=[]
    for i,(u,v) in enumerate(pairs):
        assert 0<u<v and gcd(u,v)==1 and u%2==v%2==1
        tr=(u*v,(v*v-u*u)//2,(v*v+u*u)//2)
        assert tr==(t1,t2)[i]
        record=(triple((u,v),7),line((u,v),49))
        assert record in states
        seen[i].add(record)
        labels.append(record)
    if previous:
        u,v=previous
        assert pairs==(spinors(spinors(u)[1])[1],spinors(spinors(spinors(v)[2])[0])[0])
    assert t1[1]-t1[0]==1 and 3*t2[0]-t2[2]==2
    if n<=4:
        print("mode",n,"power",q-1,"frequency",m,"triangles",t1,t2)
    if n==1:
        start=labels
    for row in range(2):
        assert (labels[row]==start[row])==((n-1)%21==0)
    previous=pairs
    t1,t2=mv(B,mv(B,t1)),mv(A,mv(A,mv(C,t2)))
assert [len(s) for s in seen]==[21,21]
assert not ({t for t,_ in seen[0]} & {t for t,_ in seen[1]})
print("PASS 1029 powers, two matrix words, exact valuations and disjoint 21-state orbits")
