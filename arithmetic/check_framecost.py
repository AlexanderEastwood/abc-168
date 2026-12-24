"""Recover basis-pair information from one independent trial at odd moduli."""
from collections import Counter, deque
from math import prod


def check(factors):
    q = prod(p**n for p,n in factors)
    count = 2*prod(p**(3*n-2)*(p*p-1) for p,n in factors)
    h = prod(p**(n-1)*(p-1 if p%4==1 else p+1) for p,n in factors)

    def pulse(u,v,w,x):
        return ((u*u+v*v)%q,(u*w+v*x)%q,(w*w+x*x)%q,(u*x-v*w)%q)

    basis = (1,0,0,1)
    seen = {basis}
    queue = deque([basis])
    initial,trial,unsigned = Counter(),Counter(),Counter()
    while queue:
        u,v,w,x = queue.popleft()
        s = pulse(u,v,w,x)
        initial[s] += 1
        solo = pulse(u,v,(2*u+w)%q,x)[:3]
        trial[s,solo] += 1
        unsigned[s[:3],solo] += 1
        for nxt in ((u,v,2*u+w,2*v+x),(w,x,2*w+u,2*x+v),
                    (w,x,2*w-u,2*x-v)):
            f = tuple(t%q for t in nxt)
            if f not in seen:
                queue.append(f)
                seen.add(f)

    assert len(seen)==count
    assert set(initial.values())=={h}
    assert set(trial.values())=={2**len(factors)}
    assert set(unsigned.values())=={2**(1+len(factors))}
    assert all(tuple(-t%q for t in s) in initial for s in initial)
    print(q, count, h, len(initial), len(trial))


if __name__=='__main__':
    print("modulus frames rotations joint one_solo")
    for factors in [[(3,1)],[(5,1)],[(7,1)],[(3,2)],[(3,1),(5,1)],[(3,1),(7,1)],[(7,2)]]:
        check(factors)
