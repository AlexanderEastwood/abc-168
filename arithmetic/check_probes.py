"""Compare the ABC action with ordered observations. Standard library."""
from collections import Counter


def act(v,n):
    u,w = v
    return (u,(w+2*u)%n), (w,(u+2*w)%n), (w,(2*w-u)%n)


def record(x,p,q):
    a,b=x
    t=pow(2,-1,p)
    F=(a*b%p,(b*b-a*a)*t%p,(a*a+b*b)*t%p)
    line=(0,b*pow(a,-1,q)%q) if a%p else (1,a*pow(b,-1,q)%q)
    return F,line


def word(s):
    x=(1,3)
    for ch in s:
        x=act(x,49)['ABC'.index(ch)]
    return x


def run(p,r):
    q=p**r
    probes=[(1,j) for j in range(p)]+[(0,1)]
    start=((1,0),(0,1))
    def canon(a,b):
        return min((a,b),tuple(tuple(-t%q for t in x) for x in (a,b)))
    seen={start}
    todo=[start]
    while todo:
        a,b=todo.pop()
        for x,y in zip(act(a,q),act(b,q)):
            z=canon(x,y)
            if z not in seen:
                seen.add(z)
                todo.append(z)
    assert len(seen)==p**(3*r-2)*(p*p-1)
    base=tuple(record(x,p,q) for x in probes)
    pairs=Counter()
    triples=set()
    distances=Counter()
    for (a,c),(b,d) in seen:
        out=tuple(record(((a*u+b*v)%q,(c*u+d*v)%q),p,q) for u,v in probes)
        pairs[out[:2]]+=1
        triples.add(out[:3])
        distances[sum(a!=b for a,b in zip(base,out))]+=1
    assert distances.pop(0)==1 and min(distances)==p-1
    assert set(pairs.values())=={2*q//p} and len(triples)==len(seen)
    print("p, q",p,q,"motions",len(seen),"choices after two, three",2*q//p,1,
          "minimum changed observations",min(distances))


if __name__=='__main__':
    assert word('CACC')==(19,27) and word('CABCCBC')==(47,41)
    assert record(word('CACC'),7,49)==record((2,8),7,49)
    for p,r in ((3,2),(3,3),(5,2),(7,2)):
        run(p,r)
