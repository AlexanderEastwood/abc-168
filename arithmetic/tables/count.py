"""Finite cross-check of the two examples. The Lean source proves the general results."""
from collections import deque
def visit(seed,branches):
    seen={seed:''}
    q=deque([seed])
    while q:
        node=q.popleft()
        for letter,edge in zip("ABC",branches(*node)):
            new=tuple(int(v%49) for v in edge)
            if new not in seen:
                seen[new]=seen[node]+letter
                q.append(new)
    return seen
states=visit((3,4,5),lambda a,b,c:[(a-2*b+2*c,2*a-b+2*c,2*a-2*b+3*c),(a+2*b+2*c,2*a+b+2*c,2*a+2*b+3*c),(-a+2*b+2*c,-2*a+b+2*c,-2*a+2*b+3*c)])
pairs=visit((1,3),lambda x,y:[(x,2*x+y),(y,x+2*y),(y,2*y-x)])
assert len(states)==1176
assert len({tuple(t%7 for t in s) for s in states})==24
assert set(pairs)=={(x,y) for x in range(49) for y in range(49) if x%7 or y%7}
assert (7,14) not in pairs and (7,15) in pairs
print(len(states),"positions mod 49, 24 residues mod 7")
print(len(pairs),"reachable pairs, (7,14) impossible, (7,15) via",pairs[7,15])
# Independent check at 343. Normalize a primitive pair by a unit
# to compute its projective direction. F is the triple map.
def label(x,y,r,s):
    t=pow(2,-1,r)
    abc=(x*y%r,t*(y*y-x*x)%r,t*(x*x+y*y)%r)
    direction=(0,y*pow(x,-1,s)%s) if x%7 else (1,x*pow(y,-1,s)%s)
    return abc,direction
labels=set()
for x in range(343):
    for y in range(343):
        if x%7 or y%7:
            labels.add((label(x,y,7,343),label(x,y,49,49)))
assert len(labels)==8232
for k in [0,1]:
    counts={}
    for v in labels:counts[v[k]]=counts.get(v[k],0)+1
    assert len(counts)==1176 and set(counts.values())=={7}
print("PASS 1176 individual readings each, 8232 joint readings mod 343")
