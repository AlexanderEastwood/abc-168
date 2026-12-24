"""Check the branch singlets, projected curvature and a two-arm experiment.

Python 3.9+, no third-party modules. Matrix entries in the rank, trace
and ideal loop checks are small Gaussian integers represented exactly by
Python complex when necessary. Rank uses rational elimination. The separate
finite-step simulation uses floating point with a 1e-10 tolerance.
"""
import sys
from pathlib import Path
from itertools import combinations
from fractions import Fraction
from math import cos, sin, pi
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'probes'))
from probe import table, orbitals, projection


def spectrum(pairs, full_names):
    # The joint invariants on X by X are the orbit indicators.
    # Count nontrivial scale-character modes on the second factor by
    # counting the length-three cycles in its permutation of those orbits.
    index={x:i for i,x in enumerate(full_names)}
    scale=[index[(tuple(2*v%7 for v in t),d)] for t,d in full_names]
    action={}
    for row in pairs:
        for j,color in enumerate(row):
            target=row[scale[j]]
            assert action.setdefault(color,target)==target
    assert all(action[action[action[i]]]==i for i in action)
    fixed=sum(i==j for i,j in action.items())
    assert (len(action)-fixed)%3==0
    return fixed+(len(action)-fixed)//3,(len(action)-fixed)//3


def singlets():
    full,_,g=table(7,49)
    _,_,g0=table(7,7)
    f=spectrum(orbitals(g,g),full)
    b=spectrum(orbitals(g0,g),full)
    assert f==(5,5) and b==(2,2)
    print('Joint invariant dimensions by detector scale character')
    print('all', [f[0],f[1],f[1]], 'coarse', [b[0],b[1],b[1]],
          'fine', [f[0]-b[0],f[1]-b[1],f[1]-b[1]])


def transfer():
    # The unnormalized invariant contraction pairs equal indices.
    # Each column is one actual scale input, each row a neutral output.
    labels,_,g=table(7,49)
    fibers,_,_=projection(labels,g)
    assert len(fibers)==56 and len(labels)==168
    for fiber in fibers:
        for move in [list(range(len(g))),*zip(*g)]:
            program=[move[x] for x in fiber]
            data=[[int(move[x]==r) for x in fiber] for r in program]
            assert data==eye(3)
            gram=mul(adj(data),data)
            gain=[[Fraction(x,len(labels)*len(program)) for x in row] for row in gram]
            assert gain==[[Fraction(int(i==j),504) for j in range(3)] for i in range(3)]
    print('Coherent scale transfer on 56 fibers and each joint branch: success 1/504')


def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def adj(a):
    return [[z.conjugate() for z in row] for row in zip(*a)]


def sub(a,b):
    return [[x-y for x,y in zip(u,v)] for u,v in zip(a,b)]


def tr(a):
    return sum(row[i] for i,row in enumerate(a))


def rank(rows):
    pivots={}
    for row in rows:
        v=[Fraction(x) for x in row]
        for i in sorted(pivots):
            if v[i]:
                v=[x-v[i]*y for x,y in zip(v,pivots[i])]
        j=next((j for j,z in enumerate(v) if z),None)
        if j is not None:
            pivots[j]=[z/v[j] for z in v]
    return len(pivots)


def flat(a):
    parts=[z for row in a for w in row for z in (w.real,w.imag)]
    assert all(int(i)==i for i in parts)
    return list(map(int,parts))


def curvature(z,w):
    return (sub(mul(adj(z),w),mul(adj(w),z)),
            sub(mul(z,adj(w)),mul(w,adj(z))))


def test_curvature():
    basis=[[[alpha*int((i,j)==(a,b)) for j in range(2)] for i in range(3)]
           for a in range(3) for b in range(2) for alpha in (1,1j)]
    forms={(i,j):curvature(basis[i],basis[j]) for i,j in combinations(range(12),2)}
    for f,g in forms.values():
        assert tr(f)+tr(g)==0
        for a in (f,g):
            assert all(a[i][j]==-a[j][i].conjugate()
                       for i in range(len(a)) for j in range(len(a)))
    ranks=(rank([flat(f)+flat(g) for f,g in forms.values()]),
           rank([flat(f) for f,g in forms.values()]),
           rank([flat(g) for f,g in forms.values()]))
    assert ranks==(12,4,9)
    print('Real curvature ranks (both, coarse, fine)',ranks)
    nonzero=0
    for i,j,k,l in combinations(range(12),4):
        values=[]
        for t in (0,1):
            pair=lambda a,b,c,d:tr(mul(forms[a,b][t],forms[c,d][t]))
            values.append(2*(pair(i,j,k,l)-pair(i,k,j,l)+pair(i,l,j,k)))
        assert sum(values)==0
        nonzero+=int(values[0]!=0)
    assert nonzero>0
    print('Trace-square cancellation on all 495 basis quadruples, nonzero pairs',nonzero)
    y=[[1j,0,0],[0,-1j,0],[0,0,0]]
    assert 2*tr(mul(y,y))==-4
    print('Independent SU(3) curvature counterexample',int((2*tr(mul(y,y))).real))


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def arc(i,j):
    # Parallel transport for a quarter great circle from e_i to e_j.
    a=eye(5)
    a[i][i]=a[j][j]=0
    a[j][i]=1
    a[i][j]=-1
    return a


def loop(i,j):
    u=mul(arc(j,3),mul(arc(i,j),arc(3,i)))
    assert u[3:]==eye(5)[3:]
    return [row[:3] for row in u[:3]]


def comm(a,b):
    return mul(mul(a,b),mul(adj(a),adj(b)))


def attenuated(i,j,d):
    # No-escape Kraus matrix after three quarter circles.
    a=eye(3)
    a[i][i]=a[j][j]=0
    a[j][i]=d*d
    a[i][j]=-d
    return a


def simulate(i,j,n):
    # Independently multiply the moving rank-three projections in five
    # dimensions. The fifth coordinate stays in the coarse band throughout.
    out=[row[:3] for row in eye(5)]
    for a,b in ((3,i),(i,j),(j,3)):
        for r in range(1,n+1):
            angle=pi*r/(2*n)
            v=[0]*5
            v[a],v[b]=cos(angle),sin(angle)
            proj=sub(eye(5),[[x*y for y in v] for x in v])
            proj[4][4]=0
            out=mul(proj,out)
    assert max(abs(x) for row in out[3:] for x in row)<1e-10
    return out[:3]


def near(a,b):
    return max(abs(x) for row in sub(a,b) for x in row)<1e-10


def test_interference():
    a,b=loop(0,1),loop(1,2)
    assert a==attenuated(0,1,1) and b==attenuated(1,2,1)
    w=comm(a,b)
    assert tr(w)==0 and mul(w,adj(w))==eye(3)
    assert mul(w,mul(w,w))==eye(3)
    states=[eye(3),w,mul(w,w)]
    gram=[[tr(mul(adj(x),y)) for y in states] for x in states]
    assert gram==[[3*u for u in row] for row in eye(3)]
    print('Closed-loop commutator',w)
    print('Three times relational code Gram matrix',gram)
    assert comm(a,a)==eye(3)
    for n in (2,8,64,1024):
        d=cos(pi/(2*n))**n
        m=comm(attenuated(0,1,d),attenuated(1,2,d))
        assert tr(m)==0 and tr(mul(m,m))==0
        forwards=[simulate(i,j,n) for i,j in ((0,1),(1,2))]
        backwards=[simulate(j,i,n) for i,j in ((0,1),(1,2))]
        for u,v in zip(forwards,backwards):
            assert near(adj(u),v)
        direct=mul(mul(*forwards),mul(*backwards))
        assert near(m,direct) and abs(tr(direct))<1e-10
        # The three histories have separate flag banks for the two
        # nontrivial arms. Only their zero-flag components can overlap.
        arms=[eye(3),direct,adj(direct)]
        for x,y in combinations(arms,2):
            assert abs(tr(mul(adj(x),y)))<1e-10
        prob=tr(mul(adj(m),m))/3
        assert abs(prob-tr(mul(adj(direct),direct))/3)<1e-10
        print(f'N={n:4d} no-escape probability {prob:.8f}, unconditioned visibility 0')
    assert prob>0.98
    print('Direct products of moving projectors agree to 1e-10.')
    print('All three finite history overlaps vanish with separate flag banks.')


if __name__=='__main__':
    singlets()
    transfer()
    test_curvature()
    test_interference()
    print('PASS')
