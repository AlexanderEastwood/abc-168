"""Exact reproducible checks for the three Berggren branches. Python >=3.9, stdlib only.
All counts of periods count states, not orbits. No inputs from particle physics.
"""
from itertools import combinations, product
from math import gcd
from collections import Counter
A=((1,-2,2),(2,-1,2),(2,-2,3))
B=((1,2,2),(2,1,2),(2,2,3))
C=((-1,2,2),(-2,1,2),(-2,2,3))
root=(3,4,5)
I=((1,0,0),(0,1,0),(0,0,1))
def mv(M,x,n=None):
    y=tuple(sum(i*j for i,j in zip(row,x)) for row in M)
    return y if not n else tuple(i%n for i in y)
def mm(X,Y):
    return tuple(zip(*(mv(X,col) for col in zip(*Y))))
def add(*pairs):
    return tuple(tuple(sum(c*M[i][j] for c,M in pairs) for j in range(3)) for i in range(3))
def det(M):
    (a,b,c),(d,e,f),(g,h,i)=M
    return a*(e*i-f*h)+b*(f*g-d*i)+c*(d*h-e*g)
def smith(M):
    u=gcd(*(x for row in M for x in row))
    v=gcd(*(M[i][j]*M[k][l]-M[i][l]*M[k][j]
            for (i,k),(j,l) in product(combinations(range(3),2),repeat=2)))
    return u,v//u,abs(det(M))//v
def spinors(x):
    u,v=x
    return ((u,2*u+v),(v,u+2*v),(v,2*v-u))
def triple(x,n):
    u,v=x
    h=(n+1)//2
    return (u*v%n,(v*v-u*u)*h%n,(v*v+u*u)*h%n)
def line(x,n):
    u,v=x
    return (1,v*pow(u,-1,n)%n) if gcd(u,n)==1 else (u*pow(v,-1,n)%n,1)
def system(d,m):
    # Used only with odd d and prime power m. Enumerate by actual reachable words.
    n=d*m//gcd(d,m)
    key=lambda x:(triple(x,d),line(x,m))
    pts=[(1,3)]
    index={key(pts[0]):0}
    table=[]
    for x in pts:
        row=[]
        for M,y in zip((A,B,C),spinors(x)):
            label=key(y)
            assert mv(M,triple(x,d),d)==label[0]
            if label not in index:
                index[label]=len(index)
                pts.append((y[0]%n,y[1]%n))
            row.append(index[label])
        table.append(row)
    assert all(len(set(col))==len(index) for col in zip(*table))
    return list(index),table
def period_stats(table):
    per={}
    for i in range(len(table)):
        if i not in per:
            j=i
            cyc=[]
            while True:
                cyc.append(j)
                j=table[j][1]
                if j==i:break
            per.update(dict.fromkeys(cyc,len(cyc)))
    return per
def closure(table,i,j):
    # Least equivalence compatible with all three moves identifying i with j.
    par=list(range(len(table)))
    def find(k):
        while par[k]!=k:
            par[k]=par[par[k]]
            k=par[k]
        return k
    q=[(i,j)]
    for a,b in q:
        x,y=find(a),find(b)
        if x!=y:
            par[x]=y
            q.extend(zip(table[a],table[b]))
    return tuple(map(find,range(len(table))))
def check_partitions(states,table):
    # Every nontrivial grouping identifies some pair at the root by transitivity.
    # For each candidate, form the least invariant equivalence imposing it.
    coarse=[tuple(x%7 for x in t) for t,_ in states]
    mixed=list(zip(coarse,[l for _,l in states]))
    found=Counter()
    for i in range(1,len(states)):
        if coarse[i]!=coarse[0]:continue
        parts=closure(table,0,i)
        n=len(set(parts))
        expected=mixed if mixed[i]==mixed[0] else coarse
        assert len(set(zip(parts,expected)))==n==len(set(expected))
        found[n]+=1
    assert found=={168:6,24:42}
    print("All 48 possible root identifications respecting mod 7, closure sizes",dict(sorted(found.items())))
    print("The two resulting equivalences are nested. Their joins give no more cases.")
def short_returns(bound=80):
    # Separate direct check with the 3-by-3 matrices, including all even cases.
    hits={1:[],2:[],3:[]}
    for m in range(2,bound+1):
        start=tuple(i%m for i in root)
        seen={start}
        todo=[start]
        fixed=[0,0,0]
        for x in todo:
            for op in A,B,C:
                z=mv(op,x,m)
                if z not in seen:
                    seen.add(z)
                    todo.append(z)
            y=x
            for n in range(3):
                y=mv(B,y,m)
                if y==x:fixed[n]+=1
        for n,f in enumerate(fixed,1):
            if 0<f<len(seen):hits[n].append(m)
    print('Direct partial returns across moduli 2 through',bound,hits)
    assert hits=={1:[],2:[],3:[7,14]}
def run():
    short_returns()
    b2=mm(B,B)
    b3=mm(B,b2)
    S=add((1,I),(1,B),(1,b2))
    print("I+B+B^2",S,"det",det(S))
    assert det(S)==49
    for M,s in zip([add((1,X),(-1,I)) for X in (B,b2,b3)]+[S],
                   [(2,2,2),(4,4,0),(2,14,14),(1,7,7)]):
        assert smith(M)==s
        print('Smith',s,'det',det(M))
    for M in (A,C):
        child=mv(M,root)
        cyc=[tuple(x%7 for x in child)]
        for i in range(3):cyc.append(mv(B,cyc[-1],7))
        assert len(set(cyc))==3 and cyc[0]==cyc[-1]
        print(child,'mod 7',cyc)
    for d,m in [(7,7),(7,49),(49,49),(7,343),(49,343),(343,343),(7,5)]:
        states,table=system(d,m)
        per=period_stats(table)
        stats=Counter(per.values())
        print("d,m =",d,m,"states",len(states),"period:states",dict(sorted(stats.items())))
        if m!=5:
            assert len(states)==24*(d//7)*(m//7)
            assert stats[3]==(6 if d==7 else 0)
        else:assert len(states)==144 and stats[3]==36
        if d==m==49:
            check_partitions(states,table)
            over=Counter(n for i,n in per.items() if (states[i][0][0]-states[i][0][1])%7==0)
            assert over=={21:42,42:252}
            print('Full lifts over six short-return labels',dict(sorted(over.items())))
        if d==7 and m==49:
            assert sorted({l for i,(t,l) in enumerate(states) if per[i]==3})==[(1,11),(1,40)]
            for M,x in zip((A,C),spinors((1,3))[::2]):
                label=(triple(x,d),line(x,m))
                print('Actual outer child, mixed label',label,'period',per[states.index(label)])
            assert per[0]==42
            for child,buttons,slope in [(0,'AAACBB',40),(2,'AAAAB',11)]:
                idx=0
                for b in buttons:idx=table[idx]['ABC'.index(b)]
                assert states[idx]==(states[table[0][child]][0],(1,slope))
                assert per[idx]==3 and per[table[0][child]]==6
                print('Press in order',buttons,'to reach',states[idx],'period',per[idx])
        if d==m==7:assert per[0]==6
    print("PASS")
if __name__=='__main__':run()
