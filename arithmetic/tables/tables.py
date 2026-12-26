"""Explicit deterministic transition tables for the two summaries of ABC modulo 343.
Compares equal outputs (the two summary IDs) over every reachable state.
These are tables, not a comparison with direct arithmetic on the input.
"""
from array import array
from collections import deque
from pathlib import Path
import sys, tempfile
if not __debug__: raise RuntimeError("Enable assertions")
n=343
def step(x,y):
    return ((x,(2*x+y)%n),(y,(x+2*y)%n),(y,(2*y-x)%n))
def triple(x,y):
    return x*y%n,172*(y*y-x*x)%n,172*(y*y+x*x)%n
def labels(x,y):
    a,b,c=triple(x,y)
    if x%7:
        d=y*pow(x,-1,n)%n
    else:
        d=n+x*pow(y,-1,n)%n
    return (a%49,b%49,c%49),(a%7,b%7,c%7,d)
def add(table,k):
    return table.setdefault(k,len(table))
def little16(table):
    arr=array('H',table)
    assert arr.itemsize==2
    if sys.byteorder!='little':arr.byteswap()
    return arr.tobytes()
def build():
    ids=[{}, {}, {}]
    moves=[{}, {}, {}]
    base=[{},{}]
    pairs={(1,3)}
    todo=deque([(1,3)])
    triple_to_id={}
    # Relax only the second table's obligation to recover the triple mod 7.
    directions, decoder, coarse = {}, {}, {}
    def key(s):
        a,b=labels(*s)
        i,j=add(ids[0],a),add(ids[1],b)
        return i,j,add(ids[2],(i,j))
    while todo:
        s=todo.popleft()
        prev=key(s)
        t=triple(*s)
        assert triple_to_id.setdefault(t, prev)==prev
        d=labels(*s)[1][-1]
        coarse.setdefault(d,set()).add(tuple(a%7 for a in t))
        assert decoder.setdefault((prev[0],d),prev[2])==prev[2]
        for k in range(2):
            v=tuple(a%7 for a in t)
            assert base[k].setdefault(prev[k],v)==v
        for col,dest in enumerate(step(*s)):
            if dest not in pairs:
                pairs.add(dest);todo.append(dest)
            after=key(dest)
            d2=labels(*dest)[1][-1]
            assert directions.setdefault((d,col),d2)==d2
            for k in range(3):
                assert moves[k].setdefault(3*prev[k]+col,after[k])==after[k]
    assert len(pairs)==115248 and len(triple_to_id)==57624
    assert [len(d) for d in ids]==[1176,1176,8232]
    print('all reachable generating pairs',len(pairs),'all reachable triples',len(triple_to_id))
    print('all triple transitions checked',3*len(triple_to_id))
    print('individual and joint label counts',*[len(t) for t in ids])
    assert len(directions)==392*3 and len(decoder)==8232
    assert len(coarse)==392 and {len(v) for v in coarse.values()}=={3}
    print('relaxed split: 1176 + 392 = 1568 rows, each direction merges 3 base triples')
    joint=list(ids[2])
    data=[]
    for i,m in enumerate(moves):
        assert len(m)==3*len(ids[i])
        data.append(little16(m[j] for j in range(len(m))))
    # From identical states after any input, a step must preserve identical outputs.
    with tempfile.TemporaryDirectory() as tmp:
        tables=[]
        for filename,raw in zip(('scale.u16','bearing.u16','joint.u16'),data):
            path=Path(tmp)/filename
            path.write_bytes(raw)
            v=array('H');v.frombytes(path.read_bytes())
            if sys.byteorder!='little': v.byteswap()
            tables.append(v)
        for ix,(u,v) in enumerate(joint):
            for c in range(3):
                assert joint[tables[2][3*ix+c]]==(tables[0][3*u+c],tables[1][3*v+c])
        assert joint[0]==(0,0)
    print('equivalent output for all',len(joint)*3,'joint transitions')
    split=len(data[0])+len(data[1])
    whole=len(data[2])
    print('transition bytes, 16-bit index: joint',whole,'two separate',split,
          'saving',whole-split,'(%.4f%%)'%(100*(whole-split)/whole))
    print('index loads per step: joint 1, two separate 2')
    print('minimum fixed binary ID bits: joint 14, two separate 22')
    for s in [(1,3),(8,24),(1,52)]:
        print('pair',s,'triple mod 343',triple(*s),'label IDs',key(s)[:2])
    a,b,_=key((1,3))
    c,d,_=key((8,24))
    e,f,_=key((1,52))
    assert a!=c and b==d and a==e and b!=f
if __name__=='__main__':build()
